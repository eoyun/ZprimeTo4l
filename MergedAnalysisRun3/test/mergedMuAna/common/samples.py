"""Loads samples.yaml (lumi, datasets, cross sections). Edit the YAML, not this file.

Set MERGEDMU_SAMPLES=/path/to/other.yaml to use another configuration.
"""
import os

import yaml

_PATH = os.environ.get("MERGEDMU_SAMPLES",
                       os.path.join(os.path.dirname(os.path.abspath(__file__)), "samples.yaml"))
with open(_PATH) as _f:
    _cfg = yaml.safe_load(_f)

LUMI_PB = float(_cfg["lumi_pb"])
DATA = list(_cfg["data"])
# {process: {"color": int, "groups": [{"datasets": [...], "xsec": pb}]}}
BACKGROUNDS = _cfg["backgrounds"]
SIGNAL_XSEC_PB = float(_cfg["signals"]["xsec_pb"])
SIGNAL_PLOT_SCALE = float(_cfg["signals"].get("plot_scale", 1))
SIGNALS = list(_cfg["signals"]["datasets"])
# {channel directory name: {dataset: colour}}
SIGNALS_TO_PLOT_BY_CHANNEL = {k: dict(v or {}) for k, v in (_cfg["signals"].get("plot") or {}).items()}


def _check():
    mc = [d for p in BACKGROUNDS.values() for g in p["groups"] for d in g["datasets"]]
    every = DATA + mc + SIGNALS
    dup = {d for d in every if every.count(d) > 1}
    if dup:
        raise ValueError(f"{_PATH}: datasets listed twice: {sorted(dup)}")
    for name, p in BACKGROUNDS.items():
        for g in p["groups"]:
            if not g.get("datasets") or float(g.get("xsec", 0)) <= 0:
                raise ValueError(f"{_PATH}: process {name}: group needs datasets and xsec > 0: {g}")
    missing = {d for sel in SIGNALS_TO_PLOT_BY_CHANNEL.values() for d in sel} - set(SIGNALS)
    if missing:
        raise ValueError(f"{_PATH}: signals.plot not in signals.datasets: {sorted(missing)}")


_check()


def all_datasets():
    mc = [d for p in BACKGROUNDS.values() for g in p["groups"] for d in g["datasets"]]
    return DATA + mc + SIGNALS


def signals_to_plot(channel):
    """{dataset: colour} for a channel directory name (e.g. "semiMerged3Mu")."""
    return SIGNALS_TO_PLOT_BY_CHANNEL.get(channel, {})


def is_data(dataset):
    return dataset in DATA
