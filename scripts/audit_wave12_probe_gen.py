#!/usr/bin/env python3
"""audit_wave12_probe_gen.py — generate ath/lean/probe_ax_audit12.lean (AUDIT-12 summary kernel probe).

Covers every declaration (theorem/lemma/def/abbrev) of the wave-12 modules:
  lps5 (LPS5.*), rn_gap_step5 (Rnagell.*), berndt_pilot13 (BerndtPilot13.*),
  zsigmondy_bang11 (ZsigmondyBang11.*), n91_final (N91Final.*)  [n91_final optional: --with-n91]
Each #print axioms line is verified by audit_wave9_probe.py; expected dependency set
is a subset of [propext, Classical.choice, Quot.sound].
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.join(os.path.dirname(HERE), 'lean')
OUT = os.path.join(LEAN, 'probe_ax_audit12.lean')

LPS5 = [
    'G513', 'G135', 'adj_inv_mul_mem', 'walk_to_word', 'getVert_ne_of_isCycle',
    'nf13_scale_exists', 'pgl13_eq_of_key13_eq', 'pgl135_eq_of_key5_eq',
    'pgl13_ne_of_key13_ne', 'pgl135_ne_of_key5_ne', 'no_odd_word_eq_one_513',
    'genSet_surj513', 'genSet135_surj', 'no4_513', 'no6_513', 'list_eq_three',
    'list_eq_four', 'list_eq_six', 'cycle_word_513', 'cycle_word_135',
    'no_odd_cycle_513', 'no3_cycle_513', 'no3_cycle_135', 'no4_cycle_513',
    'no6_cycle_513', 'eight_le_of_isCycle_513', 'four_le_of_isCycle_135',
    'eight_le_egirth_513', 'four_le_egirth_135', 'W135', 'adj513_append',
    'adj135_append', 'W135_close', 'isCycle_cycle4_135', 'W513', 'W513_close',
    'isCycle_cycle8_513', 'egirth_135_eq', 'girth_135_eq', 'egirth_513_eq',
    'girth_513_eq', 'lps5_showcase',
]

RNAGELL = [
    'HasV2', 'rn_gap_hasV2_zero', 'rn_gap_hasV2_ne_zero', 'rn_gap_hasV2_mul',
    'rn_gap_hasV2_mul_odd', 'rn_gap_hasV2_add_of_lt', 'rn_gap_hasV2_add_of_dvd',
    'rn_gap_hasV2_of_dvd_sub', 'rn_gap_hasV2_two_mul_succ', 'rn_gap_hasV2_of_const_add',
    'rn_gap_hasV2_one_add', 'rn_gap_pow_mod_four', 'rn_gap_odd_of_four_dvd',
    'rn_gap_lte_odd', 'rn_gap_lte_mod_four', 'rn_gap_lte_even_three',
    'rn_gap_residues_91', 'rn_gap_lte_2048', 'rn_gap_lte_2048_uniform',
    'rn_gap_h_poly', 'rn_gap_cancel_delta', 'rn_gap_residues_8283',
    'rn_gap_layer_low', 'rn_gap_layer_high', 'rn_gap_lte_pow_diff',
    'rn_gap_s_mod', 'rn_gap_t_mod', 'rn_gap_s_mod_congr', 'rn_gap_t_mod_congr',
    'rn_gap_hasV2_of_mod', 'rn_gap_hasV2_of_mod_t', 'rn_gap_norm_form_bridge',
    'rn_gap_mid_8205_val', 'rn_gap_mid_8205_norm', 'rn_gap_mid_10253_val',
    'rn_gap_mid_10253_norm', 'rn_gap_mid_12301_val', 'rn_gap_mid_12301_norm',
    'rn_gap_mid_14349_val', 'rn_gap_mid_14349_norm', 'rn_gap_mid_16397_val',
    'rn_gap_mid_16397_norm', 'rn_gap_mid_18445_val', 'rn_gap_mid_18445_norm',
    'rn_gap_mid_20493_val', 'rn_gap_mid_20493_norm', 'rn_gap_mid_22541_val',
    'rn_gap_mid_22541_norm', 'rn_gap_mid_24589_val', 'rn_gap_mid_24589_norm',
    'rn_gap_mid_26637_val', 'rn_gap_mid_26637_norm', 'rn_gap_mid_28685_val',
    'rn_gap_mid_28685_norm', 'rn_gap_mid_30733_val', 'rn_gap_mid_30733_norm',
    'rn_gap_mid_32781_val', 'rn_gap_mid_32781_norm',
]

BERNDT13 = [
    'W_eq_two_gamma_one_add_three_gamma_five', 'gamma_ten_one_3mod8_w',
    'gamma_ten_one_3mod8_uncond', 'EBlockB10K1_3mod8_uncond', 'EBlockB10K1_unconditional',
    'gamma_ten_one_unconditional', 'gamma_ten_two_3mod8', 'gamma_ten_two_7mod8',
    'gamma_ten_two_unconditional', 'gamma_ten_three_unconditional', 'gamma_ten_four_unconditional',
    'gamma_ten_five_unconditional', 'gamma_five_one_unconditional', 'gamma_five_two_unconditional',
    'EB5_one_unconditional', 'EB5_two_unconditional', 'EB10_three_unconditional',
    'EblockB1_b5_unconditional', 'eblockB1_b10_three_conjunct', 'EblockB1_b10_unconditional',
    'EblockB1_b8_unconditional', 'EBAssembly_unconditional', 'eb5one_unconditional',
    'eb5two_unconditional', 'eb8one_unconditional', 'eb8three_unconditional',
    'eb10one_unconditional', 'eb10three_unconditional', 'main_goals_unconditional',
    'gamma_set_b10_unconditional', 'delta_ten_profile_unconditional',
    'th1_delta_goal_3mod8_unconditional', 'th2_delta_goal_3mod8_unconditional',
    'th1_delta_goal_7mod8_unconditional', 'th2_delta_goal_7mod8_unconditional',
    'th3_delta_goal_unconditional', 'gamma_set_b10_fortythree', 'gamma_set_b10_seventyone',
    'EBAssembly_fortythree', 'main_goals_seventyone', 'EBlockB10K1_eleven_uncond',
    'EBAssembly_eleven',
]

BANG11 = [
    'intCast_eval_cyclotomic₂_real', 'sub_pow_totient_lt_eval_cyclotomic₂_real',
    'sub_pow_totient_le_eval_cyclotomic₂_real', 'eval_cyclotomic₂_lt_add_pow_totient_real',
    'eval_cyclotomic₂_le_add_pow_totient_real', 'eval_cyclotomic₂_pos_real',
    'sub_pow_totient_lt_eval_cyclotomic₂_int', 'sub_pow_totient_le_eval_cyclotomic₂_int',
    'eval_cyclotomic₂_pos_int', 'eval_cyclotomic₂_lt_add_pow_totient_int',
    'eval_cyclotomic₂_le_add_pow_totient_int', 'one_lt_eval_cyclotomic₂_int',
    'ne_one_eval_cyclotomic₂_int', 'two_le_eval_cyclotomic₂_int',
    'two_pow_totient_le_eval_cyclotomic₂_int', 'demo_pos_six', 'demo_pos_real_six',
    'demo_one_lt_five', 'demo_ne_one_six', 'demo_two_le_eight', 'demo_lower_lt_three_two',
    'demo_lower_le_six_three_one', 'demo_upper_lt_six_three_one', 'demo_upper_le_twelve_three_two',
    'demo_lower_lt_real_five', 'demo_two_pow_le_five_three_one', 'demo_sandwich_twelve',
    'demo_value_three_two', 'demo_value_twelve_three_two',
]

N91 = [
    'gamma_ten_one_3mod8_uncond', 'gamma_ten_one_7mod8_uncond', 'gamma_ten_one_uncond',
    'gamma_ten_two_3mod8', 'gamma_ten_two_7mod8', 'gamma_ten_two_uncond',
    'gamma_five_one_uncond', 'gamma_five_two_uncond', 'gamma_set_b10_3mod8_uncond',
    'gamma_set_b10_7mod8_uncond', 'gamma_set_b10_all', 'gamma_set_b10_th1_3mod8_uncond',
    'gamma_set_b10_th2_3mod8_uncond', 'gamma_set_b10_th1_7mod8_uncond',
    'gamma_set_b10_th2_7mod8_uncond', 'gamma_eight_one_uncond', 'gamma_set_b8_3mod8_uncond',
    'gamma_set_b8_7mod8_uncond', 'gamma_set_b8_all', 'gamma_set_b10_sixtyseven_uncond',
    'gamma_set_b10_nineteen_uncond', 'gamma_set_b10_seven_uncond', 'gamma_set_b8_eightythree_uncond',
]


def sha16(stem):
    p = os.path.join(LEAN, stem + '.lean')
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]


def main():
    with_n91 = '--with-n91' in sys.argv
    lines = []
    lines.append('-- probe_ax_audit12.lean — AUDIT-12: сводный kernel-probe волны 12 (15-16.09.2026)')
    mods = [('lps5', sha16('lps5')), ('rn_gap_step5', sha16('rn_gap_step5')),
            ('berndt_pilot13', sha16('berndt_pilot13')), ('zsigmondy_bang11', sha16('zsigmondy_bang11'))]
    if with_n91:
        mods.append(('n91_final', sha16('n91_final')))
    lines.append('-- Модули: ' + ', '.join('%s (%s)' % m for m in mods))
    lines.append('-- Каждая декларация: зависимости ⊆ [propext, Classical.choice, Quot.sound].')
    for stem, _ in mods:
        lines.append('import ' + stem)
    lines.append('')
    n = 0
    if True:
        lines.append('-- lps5 (%d decls)' % len(LPS5))
        for nm in LPS5:
            lines.append('#print axioms LPS5.' + nm)
        n += len(LPS5)
        lines.append('')
        lines.append('-- rn_gap_step5 (%d decls)' % len(RNAGELL))
        for nm in RNAGELL:
            lines.append('#print axioms Rnagell.' + nm)
        n += len(RNAGELL)
        lines.append('')
        lines.append('-- berndt_pilot13 (%d decls)' % len(BERNDT13))
        for nm in BERNDT13:
            lines.append('#print axioms BerndtPilot13.' + nm)
        n += len(BERNDT13)
        lines.append('')
        lines.append('-- zsigmondy_bang11 (%d decls)' % len(BANG11))
        for nm in BANG11:
            lines.append('#print axioms ZsigmondyBang11.' + nm)
        n += len(BANG11)
        if with_n91:
            lines.append('')
            lines.append('-- n91_final (%d decls)' % len(N91))
            for nm in N91:
                lines.append('#print axioms N91Final.' + nm)
            n += len(N91)
    lines.append('')
    text = '\n'.join(lines)
    with open(OUT, 'w', encoding='utf-8') as fh:
        fh.write(text)
    print('written: %s  prints=%d  with_n91=%s  size=%d' % (OUT, n, with_n91, len(text.encode())))
    for stem, h in mods:
        print('  %-16s sha16=%s' % (stem, h))


if __name__ == '__main__':
    main()
