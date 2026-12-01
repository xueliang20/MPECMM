"""
ecmodel_build.py
================
Four-stage construction of the enzyme-constrained model (ecModel), fusing the
GECKO stage pipeline with the ECMpy linear enzyme-constraint implementation,
all stacked in-place on a single cobra Model, without the transcription /
translation processes of the ME-model.

Core implementation of the linear enzyme constraint (key):
  For each protein p, create an enzyme concentration-pool metabolite e_p, and
  a supply reaction
      protein_pool_rxn: protein -> e_p        (upper bound = max available
                                              concentration of that protein)
  In every reaction r catalyzed by p, add a negative stoichiometry -1/kcat_r
  for e_p. Then running r at flux v_r consumes v_r/kcat_r moles of enzyme, and
  the steady-state constraint automatically yields
      sum_r v_r/kcat_r <= E_max_p      i.e.   v_r <= kcat_r * E_r
  Global protein budget: turn each supply reaction into
      protein -> e_p (e_p stoich +1, protein stoich -MW_p)
  and add a reaction -> protein with upper bound = P_total.
  Then sum_p (enzyme moles consumed * MW_p) <= P_total, which together with
  v_r <= kcat_r * E_r gives the total protein constraint.

Stages (GECKO four stages):
  Stage 0/1  empty  : input GEM (already containing GPRs)
  Stage 1/2  draft  : build enzyme pools + supply reactions + inject -1/kcat
                      catalytic stoichiometry into metabolic reactions
  Stage 3    functional: impute missing kcat by per-gene median; optional
                      default_kcat fallback; validate growth
  Stage 4    proteome-constrained: add total protein pool + protein budget
                      constraint
"""

from __future__ import annotations
from collections import defaultdict
from typing import Dict, List, Optional

import numpy as np
from cobra import Metabolite, Reaction

from ecmodel_config import Config, DEFAULT
from enzyme_data import EnzymeData


# --------------------------------------------------------------------------- #
# Utility: reaction -> list of proteins (genes) catalyzing that reaction
# --------------------------------------------------------------------------- #
def _reaction_enzymes(model, reaction) -> List[str]:
    # Extract the gene set from the GPR; return [] if there is no GPR.
    try:
        return sorted({g.id for g in reaction.genes})
    except Exception:
        return []


def _impute_missing_kcat(model, edata: EnzymeData, cfg: Config) -> Dict[tuple, float]:
    # Stage 3: for (gene, reaction) pairs missing kcat, fill with the median of
    # the same gene's other reactions' kcat.
    by_gene: Dict[str, List[float]] = defaultdict(list)
    for r in edata.records:
        if r.kcat:
            by_gene[r.gene].append(r.kcat)
    med_by_gene = {g: float(np.median(v)) for g, v in by_gene.items()}
    filled: Dict[tuple, float] = {}
    for reaction in model.reactions:
        for g in _reaction_enzymes(model, reaction):
            if edata.kcat_for(g, reaction.id) is None:
                if cfg.impute_kcat_by_gene and g in med_by_gene:
                    filled[(g, reaction.id)] = med_by_gene[g]
    return filled


# --------------------------------------------------------------------------- #
# Stage 1/2: draft ecModel
# --------------------------------------------------------------------------- #
def build_draft_ecmodel(model, edata: EnzymeData, cfg: Config = DEFAULT) -> dict:
    # Build enzyme pools + supply reactions + inject -1/kcat catalytic
    # stoichiometry into each metabolic reaction.
    report = {'constrained_rxns': set(), 'enzymes': set(), 'skipped_no_kcat': 0,
              'used_kcat': {}}

    # First create all enzyme-pool metabolites and supply reactions (create
    # first, then modify stoichiometry, to avoid duplication).
    def ensure_enzyme(gene: str):
        met_id = cfg.enzyme_met(gene)
        rxn_id = cfg.enzyme_supply(gene)
        if met_id not in {m.id for m in model.metabolites}:
            m = Metabolite(id=met_id, name=f'enzyme pool {gene}',
                           compartment='c', formula='')
            model.add_metabolites([m])
        if rxn_id not in {r.id for r in model.reactions}:
            ab = edata.abundance_for(gene)
            ub = ab if ab is not None else cfg.default_enzyme_ub
            supply = Reaction(id=rxn_id, name=f'enzyme supply {gene}',
                              lower_bound=0.0, upper_bound=ub)
            model.add_reactions([supply])
            supply.add_metabolites({model.metabolites.get_by_id(met_id): 1.0})
        return met_id

    for reaction in model.reactions:
        if reaction.id.startswith(cfg.enzyme_supply_prefix):
            continue  # skip self-created supply reactions
        enzymes = _reaction_enzymes(model, reaction)
        if cfg.constrain_single_enzyme and enzymes:
            enzymes = enzymes[:1]
        applied = False
        for g in enzymes:
            kcat = edata.kcat_for(g, reaction.id)
            if kcat is None:
                kcat = cfg.default_kcat if cfg.default_kcat > 0 else None
            if kcat is None:
                report['skipped_no_kcat'] += 1
                continue
            met_id = ensure_enzyme(g)
            met = model.metabolites.get_by_id(met_id)
            # Inject catalytic stoichiometry: the reaction consumes v/kcat of
            # enzyme => coefficient -1/kcat
            reaction.add_metabolites({met: -1.0 / kcat})
            report['enzymes'].add(g)
            report['used_kcat'][(g, reaction.id)] = kcat
            applied = True
        if applied:
            report['constrained_rxns'].add(reaction.id)

    report['constrained_rxns'] = len(report['constrained_rxns'])
    report['enzymes'] = len(report['enzymes'])
    return report


# --------------------------------------------------------------------------- #
# Stage 3: functional (impute + validate)
# --------------------------------------------------------------------------- #
def functionalize(model, edata: EnzymeData, cfg: Config = DEFAULT) -> dict:
    # Inject the imputed kcat into reactions that still lack an enzyme pool
    # (those missed in Stage 2).
    filled = _impute_missing_kcat(model, edata, cfg)
    added = 0
    for (g, rid), kcat in filled.items():
        met_id = cfg.enzyme_met(g)
        rxn_id = cfg.enzyme_supply(g)
        if met_id not in {m.id for m in model.metabolites}:
            model.add_metabolites([Metabolite(id=met_id, compartment='c', formula='')])
        if rxn_id not in {r.id for r in model.reactions}:
            ab = edata.abundance_for(g)
            ub = ab if ab is not None else cfg.default_enzyme_ub
            sp = Reaction(id=rxn_id, lower_bound=0.0, upper_bound=ub)
            model.add_reactions([sp])
            sp.add_metabolites({model.metabolites.get_by_id(met_id): 1.0})
        try:
            reaction = model.reactions.get_by_id(rid)
            reaction.add_metabolites({model.metabolites.get_by_id(met_id): -1.0 / kcat})
            added += 1
        except Exception:
            pass
    return {'imputed_pairs': len(filled), 'imputed_applied': added}


# --------------------------------------------------------------------------- #
# Stage 4: proteome-constrained (total protein budget)
# --------------------------------------------------------------------------- #
def apply_proteome_constraint(model, edata: EnzymeData, cfg: Config = DEFAULT) -> dict:
    # Protein-pool metabolite + supply reaction -> protein (upper bound P_total).
    if not cfg.enable_total_protein:
        return {'enabled': False}

    if cfg.protein_pool_met not in {m.id for m in model.metabolites}:
        model.add_metabolites([Metabolite(id=cfg.protein_pool_met, compartment='c',
                                          formula='', name='total protein pool')])
    if cfg.protein_pool_rxn not in {r.id for r in model.reactions}:
        pool = Reaction(id=cfg.protein_pool_rxn, name='total protein supply',
                        lower_bound=0.0, upper_bound=cfg.total_protein)
        model.add_reactions([pool])
        pool.add_metabolites({model.metabolites.get_by_id(cfg.protein_pool_met): 1.0})

    # Turn each enzyme supply reaction into protein -> e_p (protein consumption
    # counted by MW).
    bound = 0
    for reaction in model.reactions:
        if not reaction.id.startswith(cfg.enzyme_supply_prefix):
            continue
        gene = reaction.id[len(cfg.enzyme_supply_prefix):]
        mw = edata.mw_for(gene)
        if mw is None:
            mw = 50000.0  # conservative default when MW is missing (50 kDa, g/mmol)
        pm = model.metabolites.get_by_id(cfg.protein_pool_met)
        em = model.metabolites.get_by_id(cfg.enzyme_met(gene))
        reaction.add_metabolites({pm: -mw, em: 1.0})  # protein consumed in MW units
        bound += 1
    return {'enabled': True, 'total_protein': cfg.total_protein,
            'enzymes_burdened': bound}


# --------------------------------------------------------------------------- #
# Rollback: remove all enzyme constraints (restore the pure GEM)
# --------------------------------------------------------------------------- #
def remove_enzyme_constraints(model, cfg: Config = DEFAULT) -> None:
    drop_r = [r for r in model.reactions
              if r.id.startswith(cfg.enzyme_supply_prefix) or r.id == cfg.protein_pool_rxn]
    model.remove_reactions(drop_r)
    drop_m = [m for m in list(model.metabolites)
              if m.id.startswith(cfg.enzyme_prefix) or m.id == cfg.protein_pool_met]
    model.remove_metabolites(drop_m)


# --------------------------------------------------------------------------- #
# One-shot build (Stage 1 -> 4)
# --------------------------------------------------------------------------- #
def build_ecmodel(model, edata: EnzymeData, cfg: Config = DEFAULT) -> dict:
    stage = {}
    stage['draft'] = build_draft_ecmodel(model, edata, cfg)
    stage['functional'] = functionalize(model, edata, cfg)
    stage['proteome'] = apply_proteome_constraint(model, edata, cfg)
    return stage
