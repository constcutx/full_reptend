#!/usr/bin/env python3
"""audit_wave12_autoruns.py — sequentially re-run wave-12 author probes under AUDIT-12.

Runs audit_wave9_probe.py for each author QC probe (lps5, rn5, b13, bang11) and
records outputs; stops-on-error not needed (each runs regardless; failures are
reported). Usage: python3 ath/research/audit_wave12_autoruns.py [--with-lps5]
Default order: tmp_ax_gap5, tmp_bang11_audit, tmp_p13_probe (then tmp_lps5_ax with --with-lps5).
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RUN = os.path.join(HERE, 'audit_wave9_probe.py')

JOBS = [
    ('tmp_ax_gap5.lean', 'audit_wave12_probe_gap5_output.txt'),
    ('tmp_bang11_audit.lean', 'audit_wave12_probe_bang11_output.txt'),
    ('tmp_p13_probe.lean', 'audit_wave12_probe_p13_output.txt'),
]
if '--with-lps5' in sys.argv:
    JOBS.append(('tmp_lps5_ax.lean', 'audit_wave12_probe_lps5_output.txt'))

bad = 0
for probe, out in JOBS:
    t0 = time.time()
    r = subprocess.run([sys.executable, RUN, probe, out], cwd=ROOT,
                       capture_output=True, text=True)
    dt = round(time.time() - t0, 1)
    last = [ln for ln in (r.stdout or '').split('\n') if ln.strip()][-2:]
    print('%-22s rc=%d wall=%6.1fs | %s' % (probe, r.returncode, dt, ' // '.join(last)), flush=True)
    if r.returncode != 0:
        bad += 1
print('SUMMARY: bad=%d of %d' % (bad, len(JOBS)), flush=True)
sys.exit(1 if bad else 0)
