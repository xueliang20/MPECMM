"""
ecmodel_config.py
=================
Unified configuration and naming conventions for the enzyme-constrained model
(ecModel) toolkit.

This toolkit fuses the core ideas of two enzyme-constrained modeling methods
and merges them into a single model:
  1. GECKO  (SysBioChalmers/GECKO) -- four-stage linear enzyme-constraint
     pipeline (empty -> draft -> functional -> proteome-constrained).
  2. ECMpy  (tibbdc/ECMpy)        -- cobra-based linear enzyme-constraint
     (ecModel) implementation paradigm.

Core constraints (fully linear, solvable by any cobra-compatible solver):
  per reaction r          :  v_r <= kcat_r * E_r
  global protein budget   :  sum_r (v_r / kcat_r) * MW_r <= P_total

As requested by the user, this toolkit does NOT include the transcription /
translation expression processes of the ME-model; only the enzyme-constraint
part is kept.
"""

from dataclasses import dataclass


@dataclass
class Config:
    # ---- ID naming conventions (consistent with GECKO / ECMpy style) ----
    enzyme_prefix: str = 'e_'            # enzyme concentration-pool metabolite prefix, e.g. e_b0720
    enzyme_supply_prefix: str = 'e_s_'   # enzyme supply reaction prefix (protein pool -> enzyme)
    protein_pool_met: str = 'protein'    # total protein-pool metabolite name
    protein_pool_rxn: str = 'protein_pool'  # total protein supply reaction -> protein

    # ---- Unit conventions ----
    # flux mmol/gDW/h; enzyme concentration mmol/gDW; kcat s^-1 (*3600 to h^-1);
    # MW g/mmol; abundance mmol/gDW.
    kcat_unit_per_second: bool = True
    h_per_s: float = 3600.0

    # ---- Default irreversible reaction bounds ----
    default_lb: float = 0.0
    default_ub: float = 1000.0

    # ---- Total protein constraint (Stage 4) ----
    total_protein: float = 0.38          # P_total, g protein / gDW
    enable_total_protein: bool = True
    default_enzyme_ub: float = float('inf')  # soft cap on enzyme supply when no abundance data

    # ---- Functional-stage gap filling ----
    impute_kcat_by_gene: bool = True     # when kcat is missing, fill with the median of the same gene's other reactions
    default_kcat: float = 0.0            # if >0, add a fallback constraint for reactions with no kcat at all

    # ---- Gene / protein resolution ----
    constrain_single_enzyme: bool = False  # whether multi-enzyme reactions constrain only the primary enzyme

    solver: str = 'glpk'

    def enzyme_met(self, protein_id: str) -> str:
        return f'{self.enzyme_prefix}{protein_id}'

    def enzyme_supply(self, protein_id: str) -> str:
        return f'{self.enzyme_supply_prefix}{protein_id}'


DEFAULT = Config()
