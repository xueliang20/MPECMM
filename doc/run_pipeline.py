"""
run_pipeline.py
===============
End-to-end pipeline (Stage 0 -> 5), merging the enzyme-constraint capabilities
of GECKO + ECMpy into a single ecModel.

Command line:
  python run_pipeline.py --model eciCG875.xml \
      --kinetics kinetics.tsv [--retriever my_retriever.py:func] \
      [--predictor my_predictor.py:func] --total-protein 0.38 \
      --output ecmodel_out.xml [--report report.json] [--pfba]

Function entry:
  from run_pipeline import run
  report = run(model='eciCG875.xml', kinetics='kinetics.tsv',
               total_protein=0.38, output='ecmodel_out.xml')

The kinetics.tsv data table columns: gene_id, reaction, kcat, mw, abundance
(missing columns may be omitted).
"""

from __future__ import annotations
import argparse
import json
from typing import Optional

from ecmodel_config import Config
from ecmodel_core import load_model, save_model, model_stats
from enzyme_data import EnzymeData
from ecmodel_build import build_ecmodel
from ecmodel_simulate import growth_rate, protein_burden, scan_protein


def _load_callback(spec):
    # spec looks like module.py:func or module:func; dynamically import and get
    # the function.
    if not spec:
        return None
    mod, _, fn = spec.partition(':')
    import importlib.util
    path = mod if mod.endswith('.py') else mod + '.py'
    name = mod.replace('.py', '')
    so = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(so)
    so.loader.exec_module(module)
    return getattr(module, fn)


def run(model, kinetics=None, retriever=None, predictor=None,
        total_protein=0.38, enable_total_protein=True,
        kcat_unit_per_second=True, constrain_single_enzyme=False,
        output=None, report=None, pfba=False, protein_scan=None):
    cfg = Config(total_protein=total_protein,
                 enable_total_protein=enable_total_protein,
                 kcat_unit_per_second=kcat_unit_per_second,
                 constrain_single_enzyme=constrain_single_enzyme)

    # 1) Read the GEM (Stage 0/1: empty model)
    gem = load_model(model) if isinstance(model, str) else model
    stat_before = model_stats(gem)
    g0 = growth_rate(gem, pfba=pfba)

    # 2) Enzyme data: local table + online retrieval + kcat prediction, three-level
    #    fallback (GECKO retrieve)
    edata = EnzymeData(kcat_unit_per_second=kcat_unit_per_second)
    if kinetics:
        edata = EnzymeData.from_table(kinetics, kcat_unit_per_second=kcat_unit_per_second)
    rb = _load_callback(retriever) if isinstance(retriever, str) else retriever
    pb = _load_callback(predictor) if isinstance(predictor, str) else predictor
    if rb:
        edata.augment_with_retriever(rb)
    if pb:
        edata.augment_with_predictor(pb)
    edata.select_conservative()

    # 3) Four-stage build of the ecModel (draft -> functional -> proteome-constrained)
    stages = build_ecmodel(gem, edata, cfg)

    g1 = growth_rate(gem, pfba=pfba)
    burden = protein_burden(gem, cfg)
    pscan = scan_protein(gem, protein_scan, cfg) if protein_scan else None

    if output:
        save_model(gem, output)

    result = {
        'before': {**stat_before, 'growth': g0},
        'after': {**model_stats(gem), 'growth': g1},
        'stages': stages,
        'top_protein_burden': burden[:15],
        'protein_scan': pscan,
    }
    if report:
        with open(report, 'w', encoding='utf-8') as f:
            json.dump(result, f, indent=2, ensure_ascii=False, default=str)
    return result


def main():
    ap = argparse.ArgumentParser(
        description='Build enzyme-constrained model (GECKO + ECMpy merged)')
    ap.add_argument('--model', required=True, help='input GEM path (.xml/.json/.mat)')
    ap.add_argument('--kinetics', help='enzyme kinetics table .tsv/.csv')
    ap.add_argument('--retriever', help='online retrieval callback module.py:func')
    ap.add_argument('--predictor', help='kcat prediction callback module.py:func')
    ap.add_argument('--total-protein', type=float, default=0.38, help='P_total g/gDW')
    ap.add_argument('--no-protein-constraint', action='store_true')
    ap.add_argument('--kcat-per-second', action='store_true', default=True)
    ap.add_argument('--single-enzyme', action='store_true')
    ap.add_argument('--output', default='ecmodel_out.xml')
    ap.add_argument('--report', default=None)
    ap.add_argument('--pfba', action='store_true')
    ap.add_argument('--protein-scan', default=None,
                    help='comma-separated P_total scan values, e.g. 0.2,0.3,0.38,0.5')
    a = ap.parse_args()
    pscan = [float(x) for x in a.protein_scan.split(',')] if a.protein_scan else None
    res = run(model=a.model, kinetics=a.kinetics, retriever=a.retriever,
              predictor=a.predictor, total_protein=a.total_protein,
              enable_total_protein=not a.no_protein_constraint,
              kcat_unit_per_second=a.kcat_per_second,
              constrain_single_enzyme=a.single_enzyme,
              output=a.output, report=a.report, pfba=a.pfba, protein_scan=pscan)
    print('[BEFORE]', res['before'])
    print('[AFTER ]', res['after'])
    print('[STAGES]', res['stages'])
    print('OUTPUT_FILE:', a.output)


if __name__ == '__main__':
    main()
