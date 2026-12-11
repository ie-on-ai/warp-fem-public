"""Campaign 13: the 09 strategies, unchanged (twin_strategies.main), on measurements from the N = 16 truth
(results/13/runs/truth-n16.json). Usage: .venv/bin/python scripts/twin13_strategies.py OUT.json STRATS SIGMA TOLSCALE"""
import sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import twin13_common  # noqa: F401  (patches twin_strategies.load_truth)
import twin_strategies as ts

if __name__ == "__main__":
    ts.main()
