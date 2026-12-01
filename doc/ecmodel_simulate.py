"""
ecmodel_simulate.py
===================
Simulation and analysis layer for the ecModel
(corresponding to GECKO optimize + Stage 5).

Features:
  * fba / pfba      : flux balance analysis / flux minimization, returns growth rate.
  * protein_burden  : per-enzyme protein occupancy (g/gDW) and bottleneck ranking.
  * scan_kcat       : kcat sensitivity scan for a specified (gene, reaction).
  * scan_protein    : total protein budget P_total sensitivity scan
                      (GECKO Stage 5 protein dilution).
All analyses run on an already-built ecModel; a pure GEM (no enzyme pools) can
still run fba/pfba.
"""

from __future__ import annotations
from typing import Dict, List, Optional

import numpy as np

from ecmodel_config import Config, DEFAULT


def _solve(model, pfba: bool = False):
    with model as m:
        if pfba:
            from cobra.flux_analysis import pfba as _pfba
            v = _pfba(m)
        else:
            v = m.optimize(raise_error=False)
        return v


def fba(model, cfg: Config = DEFAULT):
    model.solver = cfg.solver if model.solver.interface.__name__ != cfg.solver else model.solver
    return _solve(model, pfba=False)


def pfba(model, cfg: Config = DEFAULT):
    return _solve(model, pfba=True)


def growth_rate(model, pfba: bool = False, cfg: Config = DEFAULT) -> Optional[float]:
    v = _solve(model, pfba=pfba)
    return v.flux_value if v.status == 'optimal' else None


# --------------------------------------------------------------------------- #
# Protein bottleneck analysis: how much protein each enzyme consumes
# (g protein / gDW)
# --------------------------------------------------------------------------- #
def protein_burden(model, cfg: Config = DEFAULT, top: int = 20) -> List[dict]:
    # Enzyme supply reaction flux * MW = that enzyme's protein occupancy.
    # Falls back to a flux ranking when there is no protein pool.
    with model as m:
        v = m.optimize(raise_error=False)
        if v.status != 'optimal':
            return []
        flux = v.fluxes
        rows = []
        for r in m.reactions:
            if not r.id.startswith(cfg.enzyme_supply_prefix):
                continue
            gene = r.id[len(cfg.enzyme_supply_prefix):]
            f = abs(float(flux.get(r.id, 0.0)))
            mw = 50000.0  # default 50 kDa; see ecmodel_build for the precise value written into stoichiometry
            # Infer MW from stoichiometry: the coefficient of protein in the
            # supply reaction is -MW
            pm = m.metabolites.get_by_id(cfg.protein_pool_met) if cfg.protein_pool_met in {mm.id for mm in m.metabolites} else None
            if pm is not None and pm in r.metabolites:
                mw = abs(r.metabolites[pm])
            rows.append({'gene': gene, 'supply_flux': f, 'protein_gdw': f * mw})
        rows.sort(key=lambda d: d['protein_gdw'], reverse=True)
        total = sum(d['protein_gdw'] for d in rows)
        for d in rows:
            d['share'] = d['protein_gdw'] / total if total > 0 else 0.0
        return rows[:top]


# --------------------------------------------------------------------------- #
# kcat sensitivity scan: change a catalytic stoichiometry -> growth response
# --------------------------------------------------------------------------- #
def _set_kcat(model, gene: str, reaction_id: str, new_kcat: float, cfg: Config):
    em = cfg.enzyme_met(gene)
    if em not in {m.id for m in model.metabolites}:
        return False
    rxn = model.reactions.get_by_id(reaction_id)
    met = model.metabolites.get_by_id(em)
    rxn.add_metabolites({met: 1.0 / rxn.metabolites[met]})  # remove old stoichiometry
    rxn.add_metabolites({met: -1.0 / new_kcat})             # set new stoichiometry
    return True


def scan_kcat(model, gene: str, reaction_id: str, kcat_values: List[float],
              cfg: Config = DEFAULT) -> List[dict]:
    out = []
    with model as m:
        for k in kcat_values:
            ok = _set_kcat(m, gene, reaction_id, k, cfg)
            g = None
            if ok:
                v = m.optimize(raise_error=False)
                g = v.flux_value if v.status == 'optimal' else None
            out.append({'kcat': k, 'growth': g})
    return out


# --------------------------------------------------------------------------- #
# Total protein budget sensitivity scan (protein dilution)
# --------------------------------------------------------------------------- #
def scan_protein(model, protein_values: List[float], cfg: Config = DEFAULT) -> List[dict]:
    out = []
    with model as m:
        if cfg.protein_pool_rxn not in {r.id for r in m.reactions}:
            return [{'P_total': p, 'growth': growth_rate(m)} for p in protein_values]
        pool = m.reactions.get_by_id(cfg.protein_pool_rxn)
        for p in protein_values:
            pool.upper_bound = p
            v = m.optimize(raise_error=False)
            out.append({'P_total': p,
                        'growth': v.flux_value if v.status == 'optimal' else None})
    return out
