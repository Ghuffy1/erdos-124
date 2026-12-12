"""Recompute the finite comparisons and match the manuscript tables."""
from pathlib import Path
import json
import math
import re
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    tex = (root / "paper" / "Powers.tex").read_text(encoding="utf8")
    data = json.loads(subprocess.check_output(
        [sys.executable, "-I", str(root / "checks" / "finite.py")]))
    assert data["mesh"] == 2048 and data["transfer_denominator"] == 10**24
    assert data["leaves"] == 251221 and len(data["exceptional"]) == 6
    pairs = [set(row) for row in data["exceptional"]]
    assert sorted(sorted(x) for x in pairs if not any(y < x for y in pairs)) == [
        [3, 4, 6], [3, 4, 7]]
    expected = []
    assert len(data["rows"]) == 37 and len(data["higher_powers"]) == 4
    for key, star in [("rows", ""), ("higher_powers", "^{*}")]:
        for row in data[key]:
            b = row["root"]
            powers = row["exponents"]
            rate = row["rate_numerator"]
            h = (row["transfer_numerator"] + 10**15 - 1) // 10**15
            base = b**math.lcm(*powers)
            assert h**10000 * base**rate < 10**90000
            expected.append((str(b), star, "".join(map(str, powers)), str(rate), str(h)))
    appendix = tex.split(r"\appendix")[1]
    printed = re.findall(r"\\\((\d+)(\^\{\*\})?\\\)&(\d+)&(\d+)&(\d+)", appendix)
    assert sorted(expected) == sorted(printed)
    assert [v["r"] for v in data["slices"]] == list(range(1, 7))
    assert sum(v["independent_cases"] for v in data["slices"]) == 312
    assert sum(v.get("extra_cases", 0) for v in data["slices"]) == 33
    for row in data["slices"]:
        extra = r"\(" + row["extra_max"] + r"\)" if "extra_max" in row else "--"
        fields = [str(row["r"]), str(row["independent_cases"]),
                  r"\(" + row["max"] + r"\)", str(row.get("extra_cases", 0)), extra]
        assert ("&".join(fields) + r"\\") in tex.splitlines()
    assert data["rank_checks"] is True
    print("PASS: 41 transfer bounds, 251221 choices, 312 independent and 33 relation cases.")
    print("PASS: both manuscript tables and finite rank comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for all finite checks.")
    main()
