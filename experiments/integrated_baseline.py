"""Run an integrated baseline stage in a scratch directory."""
import argparse
import importlib
from pathlib import Path
import sys
from time import perf_counter

from experiments import common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('foundation', 'dynamics', 'risk', 'priority', 'optimization', 'robustness', 'deployment', 'figures'))
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    common.OUT_REL = '_reproduction/integrated_reference'
    common.OUT = common.ROOT / common.OUT_REL
    common.FIGURES = common.OUT / 'figures'
    module, function = {
        'foundation': ('foundation', 'main'), 'dynamics': ('simulation', 'dynamics'),
        'risk': ('simulation', 'risk_experiments'), 'priority': ('simulation', 'priority_map'),
        'optimization': ('decisions', 'optimization'), 'robustness': ('robustness', None),
        'deployment': ('decisions', 'deployment'), 'figures': ('baseline_figures', 'main'),
    }[args.stage]
    sys.path.insert(0, str(Path(__file__).parent))
    start = perf_counter()
    if function is None:
        import runpy
        runpy.run_module('experiments.'+module, run_name='__main__')
        common.save_json(args.stage+'_receipt', dict(stage=args.stage, wall_seconds=perf_counter()-start, exit_code=0))
        return
    legacy_module = importlib.import_module('experiments.'+module)
    if args.stage == 'figures':
        # The frozen entry point refers to OUT without importing it.
        legacy_module.OUT = common.OUT
        from inspect import signature
        from matplotlib.axes import Axes
        old_boxplot = Axes.boxplot
        if 'tick_labels' not in signature(old_boxplot).parameters:
            def boxplot(axes, *args, tick_labels=None, **kwargs):
                if tick_labels is not None:
                    kwargs['labels'] = tick_labels
                return old_boxplot(axes, *args, **kwargs)
            Axes.boxplot = boxplot
    process = getattr(legacy_module, function)
    arguments = [args.workers] if args.stage == 'risk' else []
    process(*arguments)
    common.save_json(args.stage+'_receipt', dict(stage=args.stage, wall_seconds=perf_counter()-start, exit_code=0))


if __name__ == '__main__':
    main()
