#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rn_lean_audit.py - RN-DEEP: полный вывод компиляции rn_gap_step.lean
(включая #print axioms), который m2_compile/compile_one скрывают при rc=0.

Запуск: python3 ath/research/rn_lean_audit.py [file.lean]
"""
import os
import subprocess
import sys

ATH = '/home/cc/src/wmw/ath/lean'
os.environ.setdefault('LEAN_TEST', ATH)
for name in ('lean-4.34.0-rc2', 'leanprover--lean4---v4.34.0-rc2'):
    cand = os.path.join('/home/cc/.elan/toolchains', name, 'bin')
    if os.path.exists(os.path.join(cand, 'lean')):
        os.environ['LEAN_BIN'] = os.path.join(cand, 'lean')
        os.environ['LAKE_BIN'] = os.path.join(cand, 'lake')
        break

sys.path.insert(0, ATH)
import compile_one  # noqa: E402


def main() -> int:
    fname = sys.argv[1] if len(sys.argv) > 1 else 'rn_gap_step.lean'
    env = compile_one.get_env()
    cmd = [os.environ['LAKE_BIN'], 'env', 'lean', fname]
    r = subprocess.run(cmd, cwd=ATH, env=env, capture_output=True, text=True,
                       timeout=1200)
    print('rc =', r.returncode)
    print('=== STDOUT ===')
    print(r.stdout)
    print('=== STDERR ===')
    print(r.stderr)
    return 0 if r.returncode == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
