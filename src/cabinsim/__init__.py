"""cabinsim: VIP compartment noise model of team EB205 (LHT InnovAero 2026).

The technical report's method (engine -> outer shell -> sidewall -> passenger's ear) with the corrections
listed in docs/CORRECTIONS.md. Quick use in a notebook:
    from cabinsim.params import load_params
    from cabinsim.model import run
    results = run(load_params())
"""
__version__ = "0.2.0"
