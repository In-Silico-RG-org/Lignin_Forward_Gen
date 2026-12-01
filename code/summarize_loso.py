#!/usr/bin/env python
"""Leave-one-source-out summary: reads ALL held-out samples of each fold log (summarize_loo.py
reads only the first) and compares with the in-sample chi2 of the full fit, per source and total.
    python code/summarize_loso.py 'results/calibration_ref_v13a_nucdn_loso_sw-*.log' results/calibration_ref_v13a_nucdn_sw.log
"""
import glob, re, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from summarize_loo import insample_chi2

def main(pattern, full_log):
    ins = insample_chi2(full_log)
    th = ti = 0.0
    for f in sorted(glob.glob(pattern)):
        src = re.search(r"loso_sw-(\S+)\.log", f).group(1)
        lines = open(f).read().split("\n")
        i = [k for k, l in enumerate(lines) if l.startswith("held-out samples")][0]
        h = n = 0.0
        for l in lines[i + 1:]:
            p = l.split()
            if not p:
                break
            h += float(p[2]); n += ins.get(p[0], 0.0)
        th += h; ti += n
        print("%-10s held-out %7.1f  in-sample %7.1f  ratio %.2f" % (src, h, n, h / n if n else float("nan")))
    print("TOTAL held-out %.1f vs in-sample %.1f (ratio %.2f)" % (th, ti, th / ti))

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
