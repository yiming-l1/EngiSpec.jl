"""Generate circuit parity values with upstream's original netlist writer.

Usage: ENGISPEC_TEST_NGSPICE=/path/to/ngspice python test/generate_circuit_fixture.py
Development dependencies: numpy and networkx. Output is generated with ngspice;
the Julia package never imports these Python modules at runtime.
"""
from pathlib import Path
import importlib.util
import os
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BASE = Path(os.environ["ENGISPEC_UPSTREAM_DIR"]) / "engibench/problems/power_electronics"
PREFIX = "engibench.problems.power_electronics.utils."


def load(name):
    spec = importlib.util.spec_from_file_location(PREFIX + name, BASE / "utils" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


config = load("config")
load("constants")
handler = load("netlist_handler")
sweep = load("process_sweep_data")
parser = load("process_log_file")
design = [0.000015600,0.00001948,0.000015185,0.000002442,0.000009287,0.000015377,
          0.000354659,0.000706596,0.000195361,0.867615857,1,0,0,1,1,1,0,1,1,0]
with tempfile.TemporaryDirectory() as directory:
    cfg = config.Config(target_dir=directory, original_netlist_path=str(BASE / "data/5_4_3_6_10-dcdc_converter_1.net"))
    cfg, topology, edges, _ = handler.parse_topology(cfg)
    cfg = sweep.process_sweep_data(cfg, design)
    handler.rewrite_netlist(cfg, topology, edges)
    subprocess.run([os.environ["ENGISPEC_TEST_NGSPICE"], "-b", "-o", cfg.log_file_path, cfg.rewrite_netlist_path], check=True)
    values = parser.process_log_file(cfg.log_file_path)
    path = ROOT / "test/fixtures/circuit_forward.tsv"
    path.write_text("# Upstream netlist writer, ngspice 47, fixed example design\n" + "\t".join(format(v, ".17g") for v in values) + "\n")
    print(path.read_text())
