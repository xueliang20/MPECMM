"""
enzyme_data.py
==============
Layer for retrieval / cleaning / selection of enzyme kinetics data
(corresponding to GECKO's retrieve + select stages).

A unified EnzymeData container that merges three data sources by priority:
  1. Local table (TSV/CSV/DataFrame): columns gene_id, reaction, kcat, mw, abundance
  2. Online retriever callback retriever(gene, reaction) -> KineticRecord  (BRENDA/UniProt/Sabio-RK)
  3. kcat predictor callback predictor(gene, reaction) -> float            (TurnoverNumber/ML)

Cleaning: unit normalization (kcat unified to h^-1), removal of invalid values.
Selection: for multiple records of the same (gene, reaction), take the most
           conservative kcat (GECKO's select idea).
Fully usable offline: without online/predictor callbacks, only the local table
is used.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional
import numpy as np
import pandas as pd


@dataclass
class KineticRecord:
    gene: str
    reaction: str
    kcat: Optional[float] = None       # original unit; converted to h^-1 after cleaning
    km: Optional[float] = None
    mw: Optional[float] = None         # g/mmol protein molecular weight
    abundance: Optional[float] = None  # mmol/gDW proteomics abundance
    source: str = 'local'


@dataclass
class EnzymeData:
    records: List[KineticRecord] = field(default_factory=list)
    kcat_unit_per_second: bool = True
    h_per_s: float = 3600.0

    @classmethod
    def from_table(cls, path_or_df, kcat_unit_per_second: bool = True,
                   source: str = 'local') -> 'EnzymeData':
        df = path_or_df if isinstance(path_or_df, pd.DataFrame) else pd.read_csv(path_or_df, sep=None, engine='python')
        cols = {c.lower().strip(): c for c in df.columns}

        def col(*names):
            for n in names:
                if n in cols:
                    return cols[n]
            return None

        gcol = col('gene_id', 'gene', 'uniprot', 'protein')
        rcol = col('reaction', 'rxn', 'reaction_id')
        kcol = col('kcat', 'turnover', 'k_cat')
        mcol = col('km', 'k_m')
        wcol = col('mw', 'molecular_weight', 'mass')
        acol = col('abundance', 'abundance_gdw', 'prot', 'protein_conc')

        recs: List[KineticRecord] = []
        for _, row in df.iterrows():
            g = row[gcol] if gcol else None
            if pd.isna(g):
                continue
            recs.append(KineticRecord(
                gene=str(g),
                reaction=str(row[rcol]) if rcol and not pd.isna(row[rcol]) else '',
                kcat=float(row[kcol]) if kcol and not pd.isna(row[kcol]) else None,
                km=float(row[mcol]) if mcol and not pd.isna(row[mcol]) else None,
                mw=float(row[wcol]) if wcol and not pd.isna(row[wcol]) else None,
                abundance=float(row[acol]) if acol and not pd.isna(row[acol]) else None,
                source=source))
        obj = cls(records=recs, kcat_unit_per_second=kcat_unit_per_second)
        obj.clean()
        return obj

    def clean(self) -> None:
        # Unit normalization + removal of invalid values. kcat<=0 or mw<=0 set to None.
        factor = self.h_per_s if self.kcat_unit_per_second else 1.0
        for r in self.records:
            if r.kcat is not None:
                r.kcat = float(r.kcat) * factor
                if not np.isfinite(r.kcat) or r.kcat <= 0:
                    r.kcat = None
            if r.mw is not None and (not np.isfinite(r.mw) or r.mw <= 0):
                r.mw = None
            if r.abundance is not None and (not np.isfinite(r.abundance) or r.abundance < 0):
                r.abundance = None

    def augment_with_retriever(self, retriever: Callable[[str, str], Optional[KineticRecord]]) -> None:
        factor = self.h_per_s if self.kcat_unit_per_second else 1.0
        have = {(r.gene, r.reaction) for r in self.records if r.kcat}
        for r in list(self.records):
            if r.kcat is None and (r.gene, r.reaction) not in have:
                got = retriever(r.gene, r.reaction)
                if got is not None and got.kcat:
                    got.kcat = float(got.kcat) * factor
                    self.records.append(got)
        self.clean()

    def augment_with_predictor(self, predictor: Callable[[str, str], Optional[float]]) -> None:
        factor = self.h_per_s if self.kcat_unit_per_second else 1.0
        have = {(r.gene, r.reaction) for r in self.records if r.kcat}
        for r in list(self.records):
            if r.kcat is None and (r.gene, r.reaction) not in have:
                pred = predictor(r.gene, r.reaction)
                if pred:
                    r.kcat = float(pred) * factor
        self.clean()

    def select_conservative(self) -> None:
        best: Dict[tuple, KineticRecord] = {}
        for r in self.records:
            if r.kcat is None:
                continue
            k = (r.gene, r.reaction)
            if k not in best or r.kcat < best[k].kcat:
                best[k] = r
        self.records = list(best.values())

    def _index_kcat(self) -> Dict[tuple, float]:
        idx: Dict[tuple, float] = {}
        for r in self.records:
            if r.kcat is None:
                continue
            k = (r.gene, r.reaction)
            idx[k] = min(idx.get(k, r.kcat), r.kcat)
        return idx

    def kcat_for(self, gene: str, reaction: str) -> Optional[float]:
        return self._index_kcat().get((gene, reaction))

    def mw_for(self, gene: str) -> Optional[float]:
        for r in self.records:
            if r.gene == gene and r.mw:
                return r.mw
        return None

    def abundance_for(self, gene: str) -> Optional[float]:
        for r in self.records:
            if r.gene == gene and r.abundance is not None:
                return r.abundance
        return None

    def coverage(self, pairs: List[tuple]) -> float:
        if not pairs:
            return 0.0
        idx = self._index_kcat()
        hit = sum(1 for p in pairs if idx.get(tuple(p)) is not None)
        return hit / len(pairs)
