#!/usr/bin/env python3
"""Test-only stand-in for create_phylowgs_inputs.py, used to kill PHYLOWGS_CREATEINPUTMULTI's
check on its own ssm_data.txt (spec amendment 2026-12-17, Ruling 7).

The real script cannot be made to write a malformed ssm_data.txt from MAF input: its read-count
matrices are rectangular, and a variant missing from one MAF is imputed. So the module's check
can only fail on bad output through a stand-in. Put this on PATH as create_phylowgs_inputs.py
(tests/config/createinput_fake.config does that). S is the number of distinct `S<k>` labels in
the `S<k>=...` arguments. The
output shape comes from env FAKE_CPI_MODE:
  ok        header + 2 ssm rows, each with S a values and S d values
  short     as ok, but the second row's a and d each have S - 1 values
  no_d      the header and rows lack the d column
  no_rows   header only
cnv_data.txt is always header-only. Exits 0 in every mode, like a script that "succeeds" with
bad output.
"""
import os
import re
import sys


def main():
    s = len({m.group(1) for m in (re.match(r"^(S\d+)=", a) for a in sys.argv[1:]) if m})
    mode = os.environ.get("FAKE_CPI_MODE", "ok")
    if mode not in ("ok", "short", "no_d", "no_rows"):
        print(f"fake_create_phylowgs_inputs: unknown FAKE_CPI_MODE {mode!r}", file=sys.stderr)
        return 2
    vals = lambda n: ",".join(["10"] * n)
    rows = [["s0", "1_100_A_C", vals(s), vals(s)], ["s1", "1_200_G_T", vals(s), vals(s)]]
    header = ["id", "gene", "a", "d", "mu_r", "mu_v"]
    if mode == "short":
        rows[1][2], rows[1][3] = vals(s - 1), vals(s - 1)
    with open("ssm_data.txt", "w") as fh:
        h = [c for c in header if not (mode == "no_d" and c == "d")]
        fh.write("\t".join(h) + "\n")
        if mode != "no_rows":
            for r in rows:
                cells = dict(zip(header[:4], r), mu_r="0.999", mu_v="0.499")
                fh.write("\t".join(cells[c] for c in h) + "\n")
    with open("cnv_data.txt", "w") as fh:
        fh.write("cnv\ta\td\tssms\tphysical_cnvs\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
