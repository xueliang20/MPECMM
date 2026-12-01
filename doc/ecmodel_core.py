"""
ecmodel_core.py
===============
Foundation layer of the ecModel toolkit: model I/O + statistics/validation.

MATLAB loading is fault-tolerant: for incomplete models like eciCG875.mat
(missing comps / fields being None / irregular nested structures), a pure
scipy parse + manual cobra-model rebuild is used as a fallback, never crashing
midway (bypassing the strict validation of cobra.io.load_matlab_model).

This file contains no enzyme-constraint logic (that lives in ecmodel_build.py).
"""

from __future__ import annotations
from typing import Optional
import numpy as np


def _safe_get(obj, key, default=None):
    # Field access compatible with dict / scipy MatObject / numpy structured array.
    try:
        if isinstance(obj, dict):
            return obj.get(key, default)
        if hasattr(obj, key):
            return getattr(obj, key)
        dt = getattr(obj, 'dtype', None)
        if dt is not None and dt.names and key in dt.names:
            return obj[key]
    except Exception:
        pass
    return default


def _to_str(val) -> str:
    # MATLAB char array / 0-d array / scalar -> Python string.
    try:
        if val is None:
            return ''
        arr = np.asarray(val)
        if arr.size == 0:
            return ''
        flat = arr.flatten()
        if flat.dtype.kind in ('U', 'S'):
            return str(flat[0])
        try:
            return ''.join(chr(int(x)) for x in flat if int(x) > 0)
        except Exception:
            return str(flat[0])
    except Exception:
        return ''


def _to_float(val, default: float = 0.0) -> float:
    try:
        if val is None:
            return default
        arr = np.asarray(val).flatten()
        return float(arr[0]) if arr.size > 0 else default
    except Exception:
        return default


def _as_list(obj):
    if obj is None:
        return []
    if isinstance(obj, np.ndarray) and obj.ndim == 0:
        return [obj.item()]
    if hasattr(obj, '__len__'):
        return list(obj)
    return [obj]


def load_model(path: str, model_id: str = 'ecmodel'):
    # Load a metabolic model -> cobra.Model. xml/sbml/json go through native cobra; mat goes through fault-tolerant rebuild.
    from cobra.io import read_sbml_model, load_json_model
    low = path.lower()
    if low.endswith('.xml') or low.endswith('.sbml'):
        return read_sbml_model(path)
    if low.endswith('.json'):
        return load_json_model(path)
    if low.endswith('.mat'):
        return _load_mat_tolerant(path, model_id)
    return read_sbml_model(path)


def _load_mat_tolerant(path: str, model_id: str):
    from cobra import Model, Metabolite, Reaction, Gene
    from scipy.io import loadmat

    data = loadmat(path, squeeze_me=True, struct_as_record=False)
    key = next((k for k in data.keys() if not k.startswith('__')), None)
    if key is None:
        raise OSError(f'No model variable found in {path}.')
    mat = data[key]
    model = Model(model_id)

    for i, m in enumerate(_as_list(_safe_get(mat, 'mets', []))):
        mid = _to_str(_safe_get(m, 'id', f'met_{i}')) or f'met_{i}'
        comp = _to_str(_safe_get(m, 'compartment', 'c')) or 'c'
        chg = _safe_get(m, 'charge')
        model.add_metabolites([Metabolite(
            id=mid, name=_to_str(_safe_get(m, 'name', '')),
            compartment=comp, formula=_to_str(_safe_get(m, 'formula', '')),
            charge=int(_to_float(chg)) if chg is not None else None)])

    for i, g in enumerate(_as_list(_safe_get(mat, 'genes', []))):
        gid = _to_str(_safe_get(g, 'id', f'gene_{i}')) or f'gene_{i}'
        model.genes.add(Gene(id=gid, name=_to_str(_safe_get(g, 'name', ''))))

    S = _safe_get(mat, 'S', None)
    if S is None:
        S = _safe_get(mat, 'metRxnMatrix', None)
    try:
        S = np.asarray(S.toarray() if hasattr(S, 'toarray') else S, dtype=float)
        if S.ndim != 2:
            S = None
    except Exception:
        S = None

    bounds = _as_list(_safe_get(mat, 'rxnBounds', []))
    oc_raw = _safe_get(mat, 'objectiveCoefficients')
    obj_coefs = np.asarray(oc_raw).flatten() if oc_raw is not None else np.array([])

    pending_obj = []
    for i, rx in enumerate(_as_list(_safe_get(mat, 'rxns', []))):
        rid = _to_str(_safe_get(rx, 'id', f'rxn_{i}')) or f'rxn_{i}'
        lb, ub = -1000.0, 1000.0
        if i < len(bounds):
            rb = bounds[i]
            lb = _to_float(_safe_get(rb, 'lowerBound'), -1000.0)
            ub = _to_float(_safe_get(rb, 'upperBound'), 1000.0)
        r = Reaction(id=rid, name=_to_str(_safe_get(rx, 'name', '')),
                     lower_bound=lb, upper_bound=ub)
        if S is not None and S.shape[1] > i:
            col = S[:, i].flatten()
            stoic = {}
            for j, c in enumerate(col):
                if abs(c) > 1e-9 and j < len(model.metabolites):
                    stoic[model.metabolites[j]] = float(c)
            if stoic:
                r.add_metabolites(stoic)
        gr = _to_str(_safe_get(rx, 'grRules', ''))
        if gr:
            r.gene_reaction_rule = gr
        model.add_reactions([r])
        if obj_coefs.size > i and abs(obj_coefs[i]) > 1e-12:
            pending_obj.append((rid, float(obj_coefs[i])))

    for rid, oc in pending_obj:  # objective coefficient can only be set after adding to the model
        try:
            model.reactions.get_by_id(rid).objective_coefficient = oc
        except Exception:
            pass
    return model


def save_model(model, path: str) -> None:
    from cobra.io import write_sbml_model, save_json_model
    low = path.lower()
    if low.endswith('.xml') or low.endswith('.sbml'):
        write_sbml_model(model, path)
    elif low.endswith('.json'):
        save_json_model(model, path)
    else:
        raise ValueError(f'Unsupported output format: {path} (use .xml or .json)')


def model_stats(model) -> dict:
    return {'id': model.id, 'metabolites': len(model.metabolites),
            'reactions': len(model.reactions), 'genes': len(model.genes)}


def validate_growth(model) -> Optional[float]:
    try:
        v = model.optimize(raise_error=False)
        return v.flux_value if v.status == 'optimal' else None
    except Exception:
        return None
