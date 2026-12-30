#!/usr/bin/env python3
"""What can parity measurements recover?

Run the file alone or with --json. Supply --check-steane-table and the
E2 TeX source to compare the printed contrasts with finite occupation sums.
The reported probabilities, squared errors and means use rational strings.

For independent geometric occupations an even number of states preserves
every syndrome probability. An odd number can distinguish modes sharing
one column if that cutoff can be changed on a known mode alone. The
function fugacity_from_cutoffs needs the same character throughout.

The other experiments test different kinds of lost information. Exchange
the two Pauli factors in the computational basis, change the labelling of
a pinned word, or keep both measured ports at each phase. A total can stay
fixed as the alternatives change. The optical calculations use coherent
amplitudes and make no Bell claim. Sparse relative phases require nonzero
endpoints and agreement along paths in each observed component.

Python 3.9+ standard library. Run with assertions enabled. Apache-2.0.
"""

from __future__ import annotations

from collections import Counter
import argparse
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
import re
import sys
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True

QVec = List[Fraction]
QMat = List[List[Fraction]]


def _popcount(x: int) -> int:
    return bin(x).count("1")


def _parity(x: int) -> int:
    return bin(x).count("1") & 1


# ============================================================================
# 1. Order-6 Symplectic 4-Qubit Pauli Boson-Fermion Isometry & (1,4,2,8) Ranks
# ============================================================================

def verify_symplectic_pauli_boson_fermion_isometry() -> Dict[str, object]:
    """Verify:
      - T in GL_4(F_2) with columns (13, 3, 10, 2) matches the explicit 8-gate CNOT circuit,
        satisfies T^6 = I_4 and (T^2 + T + I_4)^2 = 0 (rank(T^2 + T + I_4) = 2).
      - Hermiticity, involution, transpose parity and conjugation on all 256
        Pauli labels. Also check ordered products on the sample below.
      - 120 Lambda^2(C^16) antisymmetric contacts -> Ramanujan ranks (20, 20, 40, 40);
        136 = 105 + 31 Sym^2(C^16) symmetric contacts -> full ranks (26, 20, 50, 40) =
        (19, 16, 38, 32) on 105 nonzero V_0 contacts + (7, 4, 12, 8) on 31 boundary contacts;
        contact rank differences (20-19, 20-16, 40-38, 40-32) == (1, 4, 2, 8);
        and (A_2 - A_1) + (A_6 - A_3) = -6 S^3 isolating the 9 fixed observables {6, 9, 15}^2.
    """
    t_cols = (13, 3, 10, 2)
    cnot_gates = ((3, 2), (2, 1), (2, 0), (1, 3), (1, 2), (1, 0), (0, 3), (0, 2))

    def apply_t(z: int) -> int:
        out = 0
        for b in range(4):
            if (z >> b) & 1:
                out ^= t_cols[b]
        return out

    def apply_cnot_circuit(z: int) -> int:
        cur = z
        for ctrl, targ in cnot_gates:
            if (cur >> ctrl) & 1:
                cur ^= 1 << targ
        return cur

    perm_t = tuple(apply_t(z) for z in range(16))
    assert perm_t == tuple(apply_cnot_circuit(z) for z in range(16))

    # Verify T^6 = I_4, minimal-factor q(T) = T^2 + T + I_4 has rank 2 and q(T)^2 = 0:
    powers_t: List[Tuple[int, ...]] = [tuple(range(16))]
    for _ in range(6):
        prev = powers_t[-1]
        powers_t.append(tuple(perm_t[z] for z in prev))
    assert powers_t[6] == tuple(range(16))
    assert all(powers_t[k] != tuple(range(16)) for k in range(1, 6))

    q_map = tuple(z ^ powers_t[1][z] ^ powers_t[2][z] for z in range(16))
    assert len(set(q_map)) == 4  # image size 2^2 = 4 => rank 2 over F_2
    assert all(q_map[q_map[z]] == 0 for z in range(16))  # (T^2 + T + I)^2 == 0

    f_traces = tuple(sum(1 for z in range(16) if powers_t[j][z] == z) for j in range(6))
    assert f_traces == (16, 1, 1, 4, 1, 1)

    # Contragredient map T^(-T): since T^(-1) = T^5, bit b of (T^(-T) alpha) is alpha . (T^5 e_b)
    t_inv = powers_t[5]

    def apply_t_inv_transpose(alpha: int) -> int:
        out = 0
        for b in range(4):
            if _parity(alpha & t_inv[1 << b]):
                out |= 1 << b
        return out

    # Represent each 16x16 monomial Pauli P_(x, alpha) exactly as:
    # P_(x, alpha) |z> = i^(phase_col[z]) |z ^ x>, where phase_col[z] in {0, 1, 2, 3} mod 4:
    # Since X_x Z_alpha |z> = (-1)^(alpha . z) |z ^ x> and P = i^(alpha.x mod 2) X_x Z_alpha,
    # column z maps to row r = z ^ x with i-exponent ( (alpha.x mod 2) + 2*(alpha.z mod 2) ) mod 4.
    def pauli_monomial(x: int, alpha: int) -> Tuple[int, Tuple[int, ...]]:
        b_par = _parity(alpha & x)
        phases = tuple((b_par + 2 * _parity(alpha & z)) & 3 for z in range(16))
        return x, phases

    # Verify Hermiticity, involution, transpose parity, and U_T conjugation across ALL 256 Paulis:
    sym_136 = 0
    anti_120 = 0
    for x in range(16):
        for alpha in range(16):
            b_par = _parity(alpha & x)
            _, ph = pauli_monomial(x, alpha)
            # Entry (r, c) is nonzero iff r == c ^ x, with value i^(ph[c]).
            # Transpose entry (c, r) has value i^(ph[r]) = i^(ph[c ^ x]);
            # Conjugate-transpose (Hermitian) entry has i^(-ph[c ^ x] mod 4).
            for c in range(16):
                r = c ^ x
                # The adjoint conjugates the entry at the exchanged indices.
                assert ((-ph[r]) & 3) == ph[c]
                # Applying the monomial matrix twice returns to column c with unit phase.
                assert (r ^ x) == c and ((ph[c] + ph[r]) & 3) == 0
                # P^T == (-1)^b_par P <=> ph[r] == (ph[c] + 2 * b_par) mod 4
                assert ph[r] == ((ph[c] + 2 * b_par) & 3)

            if b_par == 0:
                sym_136 += 1
            else:
                anti_120 += 1

            # Unitary conjugation: (U_T P U_T^dagger) |w> = U_T P |T^(-1) w> = i^(ph[T^(-1) w]) |T(T^(-1)w ^ x)>
            # Since T is F_2-linear, T(T^(-1) w ^ x) == w ^ T(x):
            tx = perm_t[x]
            ta = apply_t_inv_transpose(alpha)
            _, ph_target = pauli_monomial(tx, ta)
            ph_conj = tuple(ph[t_inv[w]] for w in range(16))
            assert ph_conj == ph_target

    assert sym_136 == 136 and anti_120 == 120

    # Check ordered products on the chosen labels, including equal pairs.
    sample_labels = [(0, 0), (1, 2), (6, 9), (13, 3), (10, 7), (15, 15), (5, 11), (9, 6)]
    for x, alpha in sample_labels:
        _, ph_a = pauli_monomial(x, alpha)
        b_xa = _parity(alpha & x)
        for y, beta in sample_labels:
            _, ph_b = pauli_monomial(y, beta)
            b_yb = _parity(beta & y)
            b_sum = _parity((alpha ^ beta) & (x ^ y))
            e_mod4 = (b_xa + b_yb - b_sum + 2 * _parity(alpha & y)) & 3
            _, ph_ab = pauli_monomial(x ^ y, alpha ^ beta)
            # Product P_(x,alpha) P_(y,beta) |z> = P_(x,alpha) i^(ph_b[z]) |z ^ y> = i^(ph_b[z] + ph_a[z ^ y]) |z ^ y ^ x>
            for z in range(16):
                assert ((ph_b[z] + ph_a[z ^ y]) & 3) == ((e_mod4 + ph_ab[z]) & 3)

    # Compute exact S-power traces on:
    #   - Lambda^2(C^16) (120 antisymmetric contacts V_1: all have x!=0, alpha!=0, alpha.x==1)
    #   - Full Sym^2(C^16) (136 symmetric contacts: alpha.x==0)
    #   - V_0 (105 nonzero-label symmetric contacts: x!=0, alpha!=0, alpha.x==0)
    #   - Boundary_31 (31 symmetric contacts with x==0 or alpha==0)
    s_action: Dict[Tuple[int, int], Tuple[int, int]] = {
        (x, alpha): (perm_t[x], apply_t_inv_transpose(alpha))
        for x in range(16)
        for alpha in range(16)
    }

    def trace_powers_on(subset: Set[Tuple[int, int]]) -> Tuple[int, ...]:
        cur_map = {u: u for u in subset}
        traces: List[int] = []
        for _ in range(6):
            traces.append(sum(1 for u in subset if cur_map[u] == u))
            cur_map = {u: s_action[cur_map[u]] for u in subset}
        assert cur_map == {u: u for u in subset}
        return tuple(traces)

    v1_120 = {(x, a) for x in range(16) for a in range(16) if _parity(a & x) == 1}
    sym_full_136 = {(x, a) for x in range(16) for a in range(16) if _parity(a & x) == 0}
    v0_105 = {(x, a) for (x, a) in sym_full_136 if x != 0 and a != 0}
    boundary_31 = sym_full_136 - v0_105
    assert len(v1_120) == 120 and len(sym_full_136) == 136 and len(v0_105) == 105 and len(boundary_31) == 31

    tr_v1 = trace_powers_on(v1_120)
    tr_sym = trace_powers_on(sym_full_136)
    tr_v0 = trace_powers_on(v0_105)
    tr_bnd = trace_powers_on(boundary_31)

    assert tr_v1 == (120, 0, 0, 0, 0, 0)
    assert tr_sym == (136, 1, 1, 16, 1, 1)
    assert tr_v0 == (105, 0, 0, 9, 0, 0)
    assert tr_bnd == (31, 1, 1, 7, 1, 1)
    # Check tensor trace identities: tr(Sym^2 U) = (f_j^2 + f_2j)/2, tr(Lambda^2 U) = (f_j^2 - f_2j)/2
    assert tr_sym == tuple((f_traces[j] ** 2 + f_traces[(2 * j) % 6]) // 2 for j in range(6))
    assert tr_v1 == tuple((f_traces[j] ** 2 - f_traces[(2 * j) % 6]) // 2 for j in range(6))

    # The four rows are the sums of the primitive characters at each order.
    ram_rows: Dict[int, Tuple[int, ...]] = {
        1: (1, 1, 1, 1, 1, 1),
        2: (1, -1, 1, -1, 1, -1),
        3: (2, -1, -1, 2, -1, -1),
        6: (2, 1, -1, -2, -1, 1),
    }

    def ramanujan_ranks(tr_vec: Tuple[int, ...]) -> Tuple[int, int, int, int]:
        out: List[int] = []
        for d in (1, 2, 3, 6):
            num = sum(ram_rows[d][j] * tr_vec[j] for j in range(6))
            assert num % 6 == 0
            out.append(num // 6)
        return (out[0], out[1], out[2], out[3])

    ranks_lambda2_120 = ramanujan_ranks(tr_v1)
    ranks_sym2_full_136 = ramanujan_ranks(tr_sym)
    ranks_v0_105 = ramanujan_ranks(tr_v0)
    ranks_bnd_31 = ramanujan_ranks(tr_bnd)

    assert ranks_lambda2_120 == (20, 20, 40, 40)
    assert ranks_sym2_full_136 == (26, 20, 50, 40)
    assert ranks_v0_105 == (19, 16, 38, 32)
    assert ranks_bnd_31 == (7, 4, 12, 8)

    rank_diff_v1_minus_v0 = tuple(a - b for a, b in zip(ranks_lambda2_120, ranks_v0_105))
    assert rank_diff_v1_minus_v0 == (1, 4, 2, 8)

    # Verify (A_2 - A_1) + (A_6 - A_3) == -6 S^3 in Z[S]/(S^6 - 1) and isolate {6, 9, 15}^2:
    b3_coeffs = tuple(ram_rows[2][j] - ram_rows[1][j] for j in range(6))
    b6_coeffs = tuple(ram_rows[6][j] - ram_rows[3][j] for j in range(6))
    sum_b3_b6 = tuple(b3_coeffs[j] + b6_coeffs[j] for j in range(6))
    assert b3_coeffs == (0, -2, 0, -2, 0, -2)
    assert b6_coeffs == (0, 2, 0, -4, 0, 2)
    assert sum_b3_b6 == (0, 0, 0, -6, 0, 0)  # Exact -6 * S^3

    # Fixed points of S^3 inside the 225 nonzero-label contacts (V_0 union V_1):
    s3_fixed_contacts = sorted(
        u for u in (v0_105 | v1_120)
        if s_action[s_action[s_action[u]]] == u
    )
    expected_9_fixed = sorted((x, a) for x in (6, 9, 15) for a in (6, 9, 15))
    assert s3_fixed_contacts == expected_9_fixed and len(s3_fixed_contacts) == 9
    assert all(u in v0_105 for u in s3_fixed_contacts)

    return {
        "T_columns": t_cols,
        "T_period": 6,
        "trace_U_T_powers": f_traces,
        "antisym_lambda2_dim": 120,
        "antisym_ramanujan_ranks": ranks_lambda2_120,
        "sym2_full_dim": 136,
        "sym2_full_ramanujan_ranks": ranks_sym2_full_136,
        "sym2_nonzero_v0_dim": 105,
        "sym2_nonzero_v0_ranks": ranks_v0_105,
        "sym2_boundary_31_ranks": ranks_bnd_31,
        "contact_rank_differences_d1236": rank_diff_v1_minus_v0,
        "s3_fixed_observables_count": len(s3_fixed_contacts),
        "s3_fixed_grid": (6, 9, 15),
    }


# ============================================================================
# 2. Infinite-Fock Geometric Bose-Fermi H-Syndrome Marginal Equivalence
# ============================================================================

def fugacity_from_cutoffs(even, three, five, *, column: int, mask: int) -> Optional[Fraction]:
    """Recover one fugacity from signed parity means at a fixed check.

    Change only this column's mode from an even number of retained states
    to three and five. Other participating modes keep their joint factor.
    None means this check does not observe the selected mode.
    """
    if any(type(i) is not int or i < 0 for i in (column, mask)):
        raise ValueError("column and mask must be nonnegative binary labels")
    a, b, c = map(Fraction, (even, three, five))
    if not 0 < a <= min(b,c) or max(b,c) > 1:
        raise ValueError("incompatible parity means")
    if not mask and a != 1:
        raise ValueError("the constant character must have mean one")
    if not _parity(column & mask):
        if b != a or c != a:
            raise ValueError("an unread mode cannot change this mean")
        return None
    # On the same mode the ratios recover x^3 and x^5. Taking
    # two perfectly good readings on different modes can break this.
    u, v = (b-a)/(b+a), (c-a)/(c+a)
    if u == v == 0:
        return Fraction(0)
    if u**5 != v**3:
        raise ValueError("no common fugacity for these cutoff changes")
    x = u*u/v
    if a > (1-x)/(1+x):
        raise ValueError("the other modes would need a factor above one")
    return x


def verify_infinite_fock_bose_fermi_syndrome_equivalence() -> Dict[str, object]:
    """Prove and verify over exact Fraction arithmetic that independent geometric bosonic modes
    n_i = 2 k_i + eps_i (0 <= q_i < 1) satisfy Z_s^B(q) = Z_s^F(q) prod_i (1 - q_i^2)^(-1) and
    Pr_B(H n == s mod 2) == Pr_F(H eps == s) across all 2^r syndromes with zero Fock truncation.
    """
    def check_code_instance(col_labels: Sequence[int], r_bits: int, qs: Sequence[Fraction]) -> Dict[str, object]:
        n_modes = len(col_labels)
        assert len(qs) == n_modes and all(0 <= q < 1 for q in qs)

        # Exact Fermi sector polynomials Z_s^F(q) by direct 2^n state sum:
        z_fermi = [Fraction(0)] * (1 << r_bits)
        for eps_mask in range(1 << n_modes):
            syn = 0
            w_q = Fraction(1)
            for idx in range(n_modes):
                if (eps_mask >> idx) & 1:
                    syn ^= col_labels[idx]
                    w_q *= qs[idx]
            z_fermi[syn] += w_q

        # Independently project by the binary characters.
        # Z_s^F(q) = 2^(-r) sum_alpha (-1)^(alpha.s) prod_i (1 + (-1)^(alpha.h_i) q_i)
        z_walsh: List[Fraction] = []
        dual_prods: List[Fraction] = []
        for alpha in range(1 << r_bits):
            p_acc = Fraction(1)
            for idx in range(n_modes):
                sgn = -1 if _parity(alpha & col_labels[idx]) else 1
                p_acc *= (1 + sgn * qs[idx])
            dual_prods.append(p_acc)
        for s in range(1 << r_bits):
            acc = Fraction(0)
            for alpha in range(1 << r_bits):
                sgn = -1 if _parity(alpha & s) else 1
                acc += sgn * dual_prods[alpha]
            z_walsh.append(acc / (1 << r_bits))
        assert z_walsh == z_fermi

        # Exact infinite-Fock Bose partition sector Z_s^B(q):
        # Sum_{k_i >= 0} q_i^(2 k_i) == (1 - q_i^2)^(-1) on each mode independently
        even_pair_factor = Fraction(1)
        bose_total_z = Fraction(1)
        fermi_total_z = Fraction(1)
        for q in qs:
            even_pair_factor /= (1 - q * q)
            bose_total_z /= (1 - q)
            fermi_total_z *= (1 + q)
            # Single-mode identity: (1 - q)^(-1) == (1 + q) * (1 - q^2)^(-1)
            assert Fraction(1) / (1 - q) == (1 + q) / (1 - q * q)

        z_bose = [zf * even_pair_factor for zf in z_fermi]
        assert sum(z_bose) == bose_total_z and sum(z_fermi) == fermi_total_z

        probs_bose = [zb / bose_total_z for zb in z_bose]
        probs_fermi = [zf / fermi_total_z for zf in z_fermi]
        assert probs_bose == probs_fermi and sum(probs_bose) == Fraction(1)


        # Recover exact grouped attenuation directly from normalized syndrome masses.
        chars = [sum(((-1 if _parity(a & s) else 1) * p
                      for s, p in enumerate(probs_bose)), Fraction(0))
                 for a in range(1 << r_bits)]
        assert all(c > 0 for c in chars)
        for h in range(1, 1 << r_bits):
            group = math.prod((1-q)/(1+q) for label, q in zip(col_labels, qs) if label == h)
            numerator = math.prod(chars[a] for a in range(1 << r_bits) if _parity(a & h))
            denominator = math.prod(chars[a] for a in range(1 << r_bits) if not _parity(a & h))
            assert numerator == denominator * group ** (1 << (r_bits-1))

        # Scope guard witness: mean total occupation differs strictly whenever any q_i > 0:
        mean_n_bose = sum((q / (1 - q) for q in qs), Fraction(0))
        mean_eps_fermi = sum((q / (1 + q) for q in qs), Fraction(0))
        if any(q > 0 for q in qs):
            assert mean_n_bose > mean_eps_fermi

        return {
            "probs": probs_bose,
            "mean_bose_occupation": mean_n_bose,
            "mean_fermi_occupation": mean_eps_fermi,
        }

    # Instance A: Inhomogeneous [7,4,3] Hamming check (r = 3, columns 1..7)
    res_743 = check_code_instance(
        tuple(range(1, 8)),
        3,
        tuple(Fraction(k + 1, 2 * k + 5) for k in range(7)),
    )
    # Instance B: Extended [8,4,4] check (r = 4, columns (col << 1) | 1 for col in 0..7)
    res_844 = check_code_instance(
        tuple((c << 1) | 1 for c in range(8)),
        4,
        tuple(Fraction(1, k + 2) for k in range(8)),
    )
    # Six columns in four dimensions at a common fugacity of one half.
    res_p1e = check_code_instance((4, 5, 6, 7, 8, 9), 4, (Fraction(1, 2),) * 6)
    p1e_probs = res_p1e["probs"]
    assert isinstance(p1e_probs, list)
    assert p1e_probs[0] == Fraction(76, 729) and p1e_probs[1] == Fraction(49, 729)

    p743_probs = res_743["probs"]
    assert isinstance(p743_probs, list)


    # Equal columns retain the product of the two attenuations.
    # A zero column contributes to none of the character products.
    labels = (2, 1, 3, 2, 0)
    qs_shared = (Fraction(1,3), Fraction(1,2), Fraction(1,5), Fraction(1,4), Fraction(3,7))
    rival = (Fraction(0), qs_shared[1], qs_shared[2], Fraction(7,13), Fraction(0))
    shared = check_code_instance(labels, 2, qs_shared)
    assert shared["probs"] == check_code_instance(labels, 2, rival)["probs"]

    def contrast(x, states):
        # Accumulate even and odd masses separately. A complete pair
        # cancels the cutoff dependence before any decimal conversion.
        weights = [x**j for j in range(states)]
        return (sum(weights[::2])-sum(weights[1::2]))/sum(weights)

    def characters(xs, cuts):
        factors = [contrast(x,d) for x,d in zip(xs,cuts)]
        return [math.prod(f for h,f in zip(labels,factors) if _parity(a & h))
                for a in range(4)]

    reference = [sum((-1)**_parity(a & s)*p for s,p in enumerate(shared["probs"]))
                 for a in range(4)]
    assert reference == [1, Fraction(2,9), Fraction(1,5), Fraction(1,10)]
    recovered = []
    for xs in (qs_shared,rival):
        for cuts in ((2,2,2,2,2), (2,2,2,2,3), (2,3,2,2,2), (3,3,2,2,3)):
            assert (characters(xs,cuts) != reference) == any(
                x > 0 and d%2 and h for x,d,h in zip(xs,cuts,labels))
        # Read each mode at its own address, including the repeated
        # label, the cold case, and characters that do not see it.
        for mode,h in enumerate(labels):
            table = [characters(xs,[d if i==mode else 2 for i in range(len(xs))])
                     for d in (3,5)]
            for mask,a in enumerate(reference):
                b,c = (char[mask] for char in table)
                x = fugacity_from_cutoffs(a,b,c,column=h,mask=mask)
                assert x == (xs[mode] if _parity(mask & h) else None)
                if mode==0 and mask==2:
                    recovered.append([str(z) for z in (a,b,c,x)])

    # Table 1. Compare an actual convolution over the seven modes with
    # the single contrast whose fourth power occurs in every nonzero check.
    cutoff_errors, contrasts = {}, {}
    fugacities = (Fraction(1,3), Fraction(1,2), Fraction(2,3))
    infinite_laws = {q: check_code_instance(tuple(range(1,8)), 3, (q,)*7)["probs"]
                     for q in fugacities}
    for states in (4,5,6,7):
        row, values = [], []
        for q in fugacities:
            a = contrast(q,states)
            values.append(str(a))
            even, odd = (1+a)/2, (1-a)/2
            distribution = [Fraction(1)]+[Fraction(0)]*7
            for column in range(1,8):
                distribution = [even*distribution[s]+odd*distribution[s ^ column]
                                for s in range(8)]
            assert distribution == [(1+7*a**4)/8]+[(1-a**4)/8]*7
            error = sum(abs(p-target) for p,target in zip(distribution,infinite_laws[q]))
            assert error == Fraction(7,4) * (a**4-((1-q)/(1+q))**4)
            row.append(str(error))
        cutoff_errors[states], contrasts[states] = row, values
    contrasts["infinite"] = [str((1-x)/(1+x)) for x in fugacities]

    # Wrapped Modulo-L Photon-Remainder Thermometry & Quantum-Efficiency Thinning Inverse
    wrapped_thermometry_checks = 0
    # Different moduli at two unknown energies with known separation.
    # Build both distributions from their geometric masses. A common
    # change of the energy levels changes each ratio but cancels in theirs.
    for unit_weight in (Fraction(1, 2), Fraction(1, 3)):
        for energy in (1, 2, 4):
            for spacing in (1, 3):
                ratios = []
                for level, modulus in ((energy, 3), (energy + spacing, 5)):
                    weights = [unit_weight ** (level * r) for r in range(modulus)]
                    total = sum(weights)
                    first, second = weights[0] / total, weights[1] / total
                    ratios.append(second / first)
                assert ratios[1] / ratios[0] == unit_weight ** spacing
    for q_src in (Fraction(0), Fraction(1, 7), Fraction(2, 3), Fraction(9, 10)):
        for l_wrap in range(1, 8):
            h_l_q = sum((q_src ** r_rem for r_rem in range(l_wrap)), Fraction(0))
            assert (1 - q_src) * h_l_q == 1 - (q_src ** l_wrap)
            rem_probs = [(q_src ** r_rem) / h_l_q for r_rem in range(l_wrap)]
            assert sum(rem_probs, Fraction(0)) == Fraction(1)

            # Verify exact Q, R independence across n = 0 .. 3*L - 1:
            q_quot_factor = q_src ** l_wrap
            for n_cnt in range(3 * l_wrap):
                quot_k, rem_r = divmod(n_cnt, l_wrap)
                p_quot = (1 - q_quot_factor) * (q_quot_factor ** quot_k)
                assert p_quot * rem_probs[rem_r] == (1 - q_src) * (q_src ** n_cnt)

            # The bin ratio is exact. Converting the same ratio to a
            # temperature twice would give no independent check.
            if l_wrap >= 2:
                assert rem_probs[1] / rem_probs[0] == q_src

            # Sub-unity detector quantum efficiency eta in (0, 1] binomial thinning & exact inverse:
            for eta_det in (Fraction(0), Fraction(1, 4), Fraction(2, 5), Fraction(1)):
                q_det = (eta_det * q_src) / (1 - q_src + eta_det * q_src)
                # Generating function identity: (1 - q)/(1 - q*(1 - eta + eta*z)) == (1 - q_det)/(1 - q_det*z)
                for z_gen in (Fraction(-1), Fraction(0), Fraction(1, 2)):
                    assert (1 - q_src) / (1 - q_src * (1 - eta_det + eta_det * z_gen)) == (1 - q_det) / (
                        1 - q_det * z_gen
                    )
                if eta_det == 0:
                    assert q_det == 0  # Zero efficiency leaves source q-family unresolved
                elif l_wrap >= 2:
                    h_l_det = sum((q_det ** r_rem for r_rem in range(l_wrap)), Fraction(0))
                    p_det_0 = Fraction(1) / h_l_det
                    p_det_1 = q_det / h_l_det
                    q_det_obs = p_det_1 / p_det_0
                    q_inverted = q_det_obs / (eta_det + (1 - eta_det) * q_det_obs)
                    assert q_inverted == q_src
                wrapped_thermometry_checks += 1

    return {
        "hamming_743_p0": str(p743_probs[0]),
        "steane_cutoff_l1": cutoff_errors,
        "steane_contrasts": contrasts,
        "shared_column_even_three_five_fugacity": recovered,
        "mean_bose_vs_fermi_743": (str(res_743["mean_bose_occupation"]),
                                   str(res_743["mean_fermi_occupation"])),
        "p1e_six_column_p0_p1": (str(p1e_probs[0]), str(p1e_probs[1])),
        "syndromes_verified_total": sum(len(r["probs"]) for r in (res_743,res_844,res_p1e)),
        "wrapped_thermometry_checks": wrapped_thermometry_checks,
    }


# ============================================================================
# 3. Steane Kernel, Active 6-Epoch Pinned-Code Continuation & 4-Seat Interferometer
# ============================================================================

def verify_steane_chiral_kernel_and_puncture_residual() -> Dict[str, object]:
    """Verify:
      1. Canonical [7,4,3] CSS self-orthogonality C_perp subset C (C = C_perp sqcup (C_perp ^ 0x7F)).
      2. Dual reciprocal cyclic [7,4,3] codes (x^3 + x + 1 and x^3 + x^2 + 1) meet in {0, 0x7F}
         (64 complement classes under joint syndromes, lifted bijectively to 128 words by parity p = Z_bar).
      3. [8,4,4] Steiner S(3,4,8) 70 = 56 + 14 four-channel split, and bit-7 vs bit-0 puncture
         inter-chart residual {0, 8, 17, 34, 68} (nonzero XOR = 127).
      4. 4-seat dual-codeword optical interferometer: ALL 1-, 2-, and 3-seat marginals of
         [8,4,4] and [7,4,3] have 0 contrast while 4-seat dual supports give unit contrast +1.
      5. When a rotating chart and a changing puncture return together,
         continuation in the recorded coordinates preserves the whole law.
         The codeword alone can lose even the next probability.
    """
    def span_gf2(gens: Sequence[int]) -> Set[int]:
        out: Set[int] = {0}
        for g in gens:
            out |= {s ^ g for s in tuple(out)}
        return out

    # 3a. Canonical [7,4,3] CSS structure & [8,4,4] parity extension
    h7_rows = (0x55, 0x33, 0x0F)

    def syn7_canon(w: int) -> int:
        return _parity(w & h7_rows[0]) | (_parity(w & h7_rows[1]) << 1) | (_parity(w & h7_rows[2]) << 2)

    def leader7_canon(s: int) -> int:
        return (1 << (7 - s)) if s else 0

    c7_canon = {w for w in range(128) if syn7_canon(w) == 0}
    c7_perp = span_gf2(h7_rows)
    assert len(c7_canon) == 16 and len(c7_perp) == 8
    assert c7_perp < c7_canon
    assert c7_canon == (c7_perp | {w ^ 0x7F for w in c7_perp})

    # 3b. Two reciprocal cyclic [7,4,3] checks (x^3 + x + 1 = 0b1011 and x^3 + x^2 + 1 = 0b1101)
    def cyc7(v: int) -> int:
        return ((v << 1) | (v >> 6)) & 0x7F

    def cyclic_code7(gen: int) -> Set[int]:
        rows: List[int] = []
        cur = gen
        for _ in range(4):
            rows.append(cur)
            cur = cyc7(cur)
        return span_gf2(rows)

    c_chiral_a = cyclic_code7(0b0001011)
    c_chiral_b = cyclic_code7(0b0001101)
    assert len(c_chiral_a) == 16 and len(c_chiral_b) == 16 and c_chiral_a != c_chiral_b
    assert (c_chiral_a & c_chiral_b) == {0, 0x7F}
    assert len({a ^ b for a in c_chiral_a for b in c_chiral_b}) == 128

    def dual_basis3(code: Set[int]) -> Tuple[int, int, int]:
        dual = [v for v in range(1, 128) if all(_parity(v & c) == 0 for c in code)]
        bas: List[int] = []
        for v in dual:
            if v not in span_gf2(bas):
                bas.append(v)
        assert len(bas) == 3
        return (bas[0], bas[1], bas[2])

    h_chiral_a = dual_basis3(c_chiral_a)
    h_chiral_b = dual_basis3(c_chiral_b)

    def syn3(rows3: Tuple[int, int, int], w: int) -> int:
        return _parity(w & rows3[0]) | (_parity(w & rows3[1]) << 1) | (_parity(w & rows3[2]) << 2)

    joint_6bit = {w: (syn3(h_chiral_a, w), syn3(h_chiral_b, w)) for w in range(128)}
    joint_ker = sorted(w for w in range(128) if joint_6bit[w] == (0, 0))
    assert joint_ker == [0, 0x7F]
    assert len(set(joint_6bit.values())) == 64
    assert len({(joint_6bit[w], _parity(w)) for w in range(128)}) == 128

    # 3c. [8,4,4] Steiner S(3,4,8) 70 = 56 information sets + 14 parity planes
    c8_ext = sorted(w | (_parity(w) << 7) for w in c7_canon)
    assert set(c8_ext) == span_gf2((0x0F, 0x33, 0x55, 0x96))
    wt4_planes = {
        frozenset(i for i in range(8) if (cw >> i) & 1)
        for cw in c8_ext
        if _popcount(cw) == 4
    }
    info_sets = 0
    parity_planes = 0
    for quad in combinations(range(8), 4):
        qset = frozenset(quad)
        proj = {tuple((cw >> i) & 1 for i in quad) for cw in c8_ext}
        if len(proj) == 16:
            info_sets += 1
        if qset in wt4_planes:
            parity_planes += 1
    assert len(wt4_planes) == 14 and info_sets == 56 and (info_sets + parity_planes) == 70

    # 3d. Canonical bit-7 puncture vs Fano bit-0 puncture inter-chart residual {0, 8, 17, 34, 68}
    f7_rows = (0x55, 0x66, 0x78)

    def syn7_fano(w: int) -> int:
        return _parity(w & f7_rows[0]) | (_parity(w & f7_rows[1]) << 1) | (_parity(w & f7_rows[2]) << 2)

    def leader7_fano(s: int) -> int:
        return (1 << (s - 1)) if s else 0

    def puncture8(w8: int, drop_bit: int) -> int:
        lo = w8 & ((1 << drop_bit) - 1)
        hi = (w8 >> (drop_bit + 1)) << drop_bit
        return (hi | lo) & 0x7F

    assert all(syn7_canon(puncture8(cw, 7)) == 0 for cw in c8_ext)
    assert all(syn7_fano(puncture8(cw, 0)) == 0 for cw in c8_ext)

    inter_chart_residuals = sorted({
        (w ^ leader7_canon(syn7_canon(w))) ^ (w ^ leader7_fano(syn7_fano(w)))
        for w in range(128)
    })
    assert inter_chart_residuals == [0, 8, 17, 34, 68]
    xor_nonzero_res = 0
    for val in inter_chart_residuals:
        xor_nonzero_res ^= val
    assert xor_nonzero_res == 0x7F == 127

    # 3e. 4-Seat Dual-Codeword Optical Interferometer:
    #     All 1-, 2-, and 3-seat marginals are uniform (0 port-difference contrast), whereas
    #     all 4-seat dual codeword supports yield unit balanced-port contrast E[I_+ - I_-] == +1.
    aff_ext_words = [
        tuple((const_b ^ _parity(lin_m & x_pt)) for x_pt in range(8))
        for const_b in (0, 1)
        for lin_m in range(8)
    ]
    zero_contrast_marginals = 0
    unit_contrast_quads = 0
    for code_words in (aff_ext_words, [w[1:] for w in aff_ext_words]):
        n_seats = len(code_words[0])
        for ord_k in (1, 2, 3):
            for seats in combinations(range(n_seats), ord_k):
                counts = Counter(tuple(cw[j] for j in seats) for cw in code_words)
                assert len(counts) == (1 << ord_k) and set(counts.values()) == {16 >> ord_k}
                # Balanced Mach-Zehnder contrast E[I_+ - I_-] = E[prod_{j in seats} (-1)^c_j]:
                contrast = sum(
                    Fraction((-1) ** sum(cw[j] for j in seats), 16) for cw in code_words
                )
                assert contrast == 0
                zero_contrast_marginals += 1
        for quad in combinations(range(n_seats), 4):
            if all(sum(cw[j] for j in quad) % 2 == 0 for cw in code_words):
                i_plus_mean = sum(
                    Fraction((1 + ((-1) ** sum(cw[j] for j in quad))) ** 2, 4 * 16) for cw in code_words
                )
                i_minus_mean = sum(
                    Fraction((1 - ((-1) ** sum(cw[j] for j in quad))) ** 2, 4 * 16) for cw in code_words
                )
                assert i_plus_mean == 1 and i_minus_mean == 0 and (i_plus_mean - i_minus_mean) == 1
                unit_contrast_quads += 1
    assert zero_contrast_marginals == 92 + 63 and unit_contrast_quads == 14 + 7

    # The pin advances in display positions. Which label is actually
    # omitted depends on the chart at that very step.
    turn = (0,1,3,4,5,6,7,2)
    chart = tuple(range(len(turn)))
    charts = [chart]
    while True:
        chart = tuple(turn[x] for x in chart)
        if chart == charts[0]:
            break
        charts.append(chart)

    period = math.lcm(len(charts),len(turn))

    def layout(t, offset=0):
        return charts[t % len(charts)], (t+offset) % len(turn)

    aligned = [layout(t) for t in range(period)]
    shifted = [layout(t,1) for t in range(period)]
    assert len(set(aligned)) == period and set(aligned).isdisjoint(shifted)
    for i in (0,1):
        assert Counter(a[i] for a in aligned) == Counter(a[i] for a in shifted)
    omitted = [sorted({labels[j] for labels,j in pairs}) for pairs in (aligned,shifted)]
    assert omitted == [[0,1,2,4,6],[0,1,3,5,7]]

    def record(word, t):
        labels, pin = layout(t)
        displayed = sum(((word>>x)&1)<<j for j,x in enumerate(labels))
        # Here we delete a display position and check the seven
        # remaining bits in their displayed order.
        w7 = puncture8(displayed,pin)
        syn = syn7_canon(w7)
        return w7 ^ leader7_canon(syn), _parity(displayed), syn, labels, pin, t

    def recover(entry):
        code, parity, syn, labels, pin, t = entry
        assert (labels,pin) == layout(t)
        w7 = code ^ leader7_canon(syn)
        lo = w7 & ((1<<pin)-1)
        displayed = lo | ((parity ^ _parity(w7)) << pin) | ((w7-lo)<<1)
        return sum(((displayed>>j)&1)<<x for j,x in enumerate(labels))

    zero, odd = record(0,0), record(1,0)
    assert zero[0] == odd[0] == zero[2] == odd[2] == 0
    assert zero[1] != odd[1]

    def whole_continuation(history: Tuple[int, ...]) -> Dict[int, Fraction]:
        prob = Fraction(1 + (history[0] & 1), 3)
        return {history[-1] ^ 1: prob, history[-1] ^ 2: 1 - prob}

    assert whole_continuation((0,))[1] != whole_continuation((1,)).get(1, Fraction(0))

    def continue_joint_law(
        law: Mapping[Tuple[Any, ...], Fraction],
        kernel: Callable[[Tuple[Any, ...]], Mapping[Any, Fraction]],
    ) -> Dict[Tuple[Any, ...], Fraction]:
        nxt_law: Dict[Tuple[Any, ...], Fraction] = {}
        for hist, p_h in law.items():
            for nxt_state, p_trans in kernel(hist).items():
                ext = (*hist, nxt_state)
                nxt_law[ext] = nxt_law.get(ext, Fraction(0)) + p_h * p_trans
        return nxt_law

    def unpin(history):
        return tuple(recover(entry) for entry in history)

    seed = {(w,): Fraction(w+1, 256*257//2) for w in range(256)}
    plain = seed
    encoded = {(record(w,0),): mass for (w,),mass in seed.items()}
    # A successful round trip of a precomputed history cannot show
    # whether its next step could be taken from the retained evidence.
    for t in range(1,period+1):
        def transition(h):
            return whole_continuation(h) if len(h)==1 else {h[0]^h[-1]: Fraction(1)}

        def from_records(entries):
            return {record(w,len(entries)): p for w,p in transition(unpin(entries)).items()}

        plain = continue_joint_law(plain,transition)
        encoded = continue_joint_law(encoded,from_records)
        assert {unpin(h):p for h,p in encoded.items()} == plain
    assert all(h[0][3:5]==h[-1][3:5] and h[0][-1]!=h[-1][-1] for h in encoded)

    return {
        "chiral_joint_kernel": joint_ker,
        "chiral_complement_classes": 64,
        "parity_lifted_bijection_words": 128,
        "steiner_s348_split_70": {"information_sets": info_sets, "parity_planes": parity_planes},
        "puncture_inter_chart_residual": inter_chart_residuals,
        "em18d0_zero_contrast_marginals": zero_contrast_marginals,
        "em18d0_unit_contrast_dual_quads": unit_contrast_quads,
        "rotating_pinned_epochs_commuted": period+1,
        "joint_chart_period": period,
        "omitted_labels_by_alignment": omitted,
    }


# ============================================================================
# 4. Spin-1 Signature, Balanced Port-Sum Self-Calibration & Phase-Loop Closure
# ============================================================================

QComplex = Tuple[Fraction, Fraction]  # Exact Gaussian rational x + i*y in Q(i)


def _qc_add(a: QComplex, b: QComplex, sign: int = 1) -> QComplex:
    return (a[0] + sign * b[0], a[1] + sign * b[1])


def _qc_mul(a: QComplex, b: QComplex) -> QComplex:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _qc_conj(a: QComplex) -> QComplex:
    return (a[0], -a[1])


def _qc_norm2(a: QComplex) -> Fraction:
    return a[0] * a[0] + a[1] * a[1]


def _qc_div(a: QComplex, b: QComplex) -> QComplex:
    n2 = _qc_norm2(b)
    if n2 == 0:
        raise ZeroDivisionError("Gaussian rational division by zero")
    num = _qc_mul(a, _qc_conj(b))
    return (num[0] / n2, num[1] / n2)


def _mat_mul_q(a: QMat, b: QMat) -> QMat:
    m, inner, n = len(a), len(b), len(b[0])
    return [
        [sum(a[r][k] * b[k][c] for k in range(inner)) for c in range(n)]
        for r in range(m)
    ]


def _mat_T_q(a: QMat) -> QMat:
    return [[a[r][c] for r in range(len(a))] for c in range(len(a[0]))]


def _mat_inv_q(mat: QMat) -> QMat:
    n = len(mat)
    aug = [
        [Fraction(mat[r][c]) for c in range(n)] + [Fraction(1 if r == c else 0) for c in range(n)]
        for r in range(n)
    ]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def construct_xg_operator(f_vec: QVec, w_vec: QVec, g_mat: QMat) -> Tuple[QMat, Fraction, Fraction]:
    """Construct X_G = (f w^T + G^(-1) w f^T G) / 2 and return (X_G, s, N)."""
    n = len(f_vec)
    g_inv = _mat_inv_q(g_mat)
    ginv_w = [sum(g_inv[r][k] * w_vec[k] for k in range(n)) for r in range(n)]
    ft_g = [sum(f_vec[k] * g_mat[k][c] for k in range(n)) for c in range(n)]
    x_g: QMat = [
        [(f_vec[r] * w_vec[c] + ginv_w[r] * ft_g[c]) / 2 for c in range(n)]
        for r in range(n)
    ]
    s_tr = sum(w_vec[k] * f_vec[k] for k in range(n))
    f_norm2 = sum(f_vec[r] * g_mat[r][c] * f_vec[c] for r in range(n) for c in range(n))
    w_norm2 = sum(w_vec[r] * g_inv[r][c] * w_vec[c] for r in range(n) for c in range(n))
    n_prod = f_norm2 * w_norm2
    return x_g, s_tr, n_prod


def homodyne_baseline_ranges(
    signal: QComplex, imbalance: Fraction, shots: Sequence[Tuple[QComplex, Tuple[Fraction, Fraction]]],
    error: Fraction,
) -> Optional[Tuple[Tuple[Fraction, Fraction], ...]]:
    """Closed intervals of fixed port offsets compatible with all supplied shots.

    Each shot contains a complex oscillator (real, imaginary) and the measured
    (+, -) ports. Each reading may have its own additive error of at most error.
    Return None when either port has no common offset.
    """
    signal = tuple(map(Fraction,signal))
    imbalance, error = Fraction(imbalance), Fraction(error)
    if abs(imbalance) >= 1 or error < 0:
        raise ValueError("Require positive gains and a nonnegative error bound")
    residuals = [[], []]
    for oscillator, ports in shots:
        oscillator, ports = tuple(map(Fraction,oscillator)), tuple(map(Fraction,ports))
        for port, sign in enumerate((1, -1)):
            intensity = Fraction(_qc_norm2(_qc_add(signal, oscillator, sign=sign)), 2)
            residuals[port].append(ports[port] - (1 + sign * imbalance) * intensity)
    if not residuals[0]:
        raise ValueError("At least one shot is needed to bound the port offsets")
    intervals = tuple((max(values) - error, min(values) + error) for values in residuals)
    return intervals if all(low <= high for low, high in intervals) else None


def signal_from_three_differences(
    d_zero: Fraction, d_quarter: Fraction, d_half: Fraction, lo_magnitude: Fraction
) -> QComplex:
    """Recover the field from differences at 0, pi/2 and pi with fixed port offsets."""
    # Integer division with / would turn even a rational measurement
    # into a binary approximation. Preserve the supplied numbers first.
    d_zero, d_quarter, d_half, lo_magnitude = map(
        Fraction, (d_zero, d_quarter, d_half, lo_magnitude))
    if lo_magnitude <= 0:
        raise ValueError("The oscillator magnitude must be positive")
    return (
        (d_zero - d_half) / (4 * lo_magnitude),
        (2 * d_quarter - d_zero - d_half) / (4 * lo_magnitude),
    )


def homodyne_port_sum_self_calibration(
    sig_a: QComplex,
    lo_b: Fraction,
    eps_imbalance: Fraction,
    *,
    measure_opposite_phase: bool = False,
) -> Dict[str, object]:
    """Analytical balanced homodyne gain-imbalance cancellation via discarded port sum:
    Under detector gain drift (1 + eps, 1 - eps):
      D_meas(theta) = D_theta + eps*(|A|^2 + B^2),   S_meas(theta) = (|A|^2 + B^2) + eps*D_theta.
    Inverts D_theta = (D_meas - eps*S_meas)/(1 - eps^2) on every shot AND self-calibrates unknown
    eps = delta S_meas / delta D_meas when the two phases have different measured differences.
    Equal differences leave this estimate unavailable. An optional shot at pi resolves that case.
    """
    sig_a = tuple(map(Fraction,sig_a))
    lo_b, eps_imbalance = Fraction(lo_b), Fraction(eps_imbalance)
    if lo_b <= 0 or abs(eps_imbalance) >= 1:
        raise ValueError("Require B > 0 and |eps| < 1")

    def balanced_ports(beta_lo: QComplex) -> Tuple[Fraction, Fraction]:
        i_plus = _qc_norm2(_qc_add(sig_a, beta_lo, sign=+1)) / 2
        i_minus = _qc_norm2(_qc_add(sig_a, beta_lo, sign=-1)) / 2
        d_meas = (1 + eps_imbalance) * i_plus - (1 - eps_imbalance) * i_minus
        s_meas = (1 + eps_imbalance) * i_plus + (1 - eps_imbalance) * i_minus
        return d_meas, s_meas

    d_m0, s_m0 = balanced_ports((lo_b, Fraction(0)))         # theta = 0: beta = B
    d_m90, s_m90 = balanced_ports((Fraction(0), lo_b))       # theta = pi/2: beta = i*B

    # Naive difference-only quadrature reconstruction (discards S_meas):
    a_naive: QComplex = (d_m0 / (2 * lo_b), d_m90 / (2 * lo_b))
    bias_naive = _qc_add(a_naive, sig_a, sign=-1)

    # Single-shot in-situ cancellation with known eps:
    denom = 1 - eps_imbalance * eps_imbalance
    d0_corr = (d_m0 - eps_imbalance * s_m0) / denom
    d90_corr = (d_m90 - eps_imbalance * s_m90) / denom
    a_single_shot: QComplex = (d0_corr / (2 * lo_b), d90_corr / (2 * lo_b))

    # Blind self-calibration of UNKNOWN eps from port-sum difference across theta = 0 and pi/2:
    readings = [(d_m0, s_m0), (d_m90, s_m90)]
    if measure_opposite_phase:
        readings.append(balanced_ports((-lo_b, Fraction(0))))
    eps_blind = None
    for difference, total in readings[1:]:
        if difference != d_m0:
            eps_blind = (total - s_m0) / (difference - d_m0)
            break
    else:
        if measure_opposite_phase:
            # At 0, pi/2 and pi, equal quadratures imply Re A = Im A = 0.
            # The positive oscillator intensity remains in the port sum.
            eps_blind = d_m0 / s_m0
    a_blind = None
    if eps_blind is not None:
        scale = 2 * lo_b * (1 - eps_blind * eps_blind)
        a_blind = ((d_m0 - eps_blind * s_m0) / scale, (d_m90 - eps_blind * s_m90) / scale)

    return {
        "naive_complex_bias": bias_naive,
        "phase_readings": readings,
        "recovered_A_single_shot": a_single_shot,
        "blind_calibrated_eps": eps_blind,
        "recovered_A_blind": a_blind,
    }


def verify_spin1_homodyne_and_coherence_loops() -> Dict[str, object]:
    """Verify:
      1. X_G = (f w^T + G^(-1) w f^T G) / 2 Spin-1 signature (s = 20, N = 420, eig_prod = -5)
         and contragredient chart invariance vs fixed-G break (-5 -> -227/4).
      2. Balanced homodyne gain-imbalance cancellation via discarded port sum S_meas
         (both single-shot and blind unknown-eps two-phase self-calibration + U^dagger A return).
      3. Sparse coherence phase-loop closure Gamma_{ij}*Gamma_{jk} - Gamma_{jj}*Gamma_{ik} == 0,
         2-component -> 1-component U(1) phase locking across a bridge baseline, operator-reader
         trace duality, and detection of rank-2 incoherent thermal contamination invisible to 2-port
         Cauchy-Schwarz magnitude checks.
    """
    # 4a. Spin-1 X_G signature & contragredient co-transport check
    f0 = [Fraction(3), Fraction(-2), Fraction(4), Fraction(1)]
    w0 = [Fraction(2), Fraction(-1), Fraction(3), Fraction(0)]
    i4: QMat = [[Fraction(1 if r == c else 0) for c in range(4)] for r in range(4)]
    xg, s_val, n_val = construct_xg_operator(f0, w0, i4)
    eig_prod_2d = (s_val * s_val - n_val) / 4
    assert s_val == Fraction(20) and n_val == Fraction(420) and eig_prod_2d == Fraction(-5)

    xg2 = _mat_mul_q(xg, xg)
    quad_poly: QMat = [
        [xg2[r][c] - 20 * xg[r][c] - (5 if r == c else 0) for c in range(4)]
        for r in range(4)
    ]
    assert _mat_mul_q(xg, quad_poly) == [[Fraction(0)] * 4 for _ in range(4)]

    j_stretch: QMat = [
        [Fraction(2), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
    ]
    j_inv = _mat_inv_q(j_stretch)
    j_inv_t = _mat_T_q(j_inv)
    f_tr = [sum(j_stretch[r][k] * f0[k] for k in range(4)) for r in range(4)]
    w_tr = [sum(j_inv_t[r][k] * w0[k] for k in range(4)) for r in range(4)]
    g_tr = _mat_mul_q(_mat_mul_q(j_inv_t, i4), j_inv)

    xg_cotrans, s_co, n_co = construct_xg_operator(f_tr, w_tr, g_tr)
    assert (s_co * s_co - n_co) / 4 == Fraction(-5)
    assert xg_cotrans == _mat_mul_q(_mat_mul_q(j_stretch, xg), j_inv)

    _, s_fixed_g, n_fixed_g = construct_xg_operator(f_tr, w_tr, i4)
    eig_prod_fixed_g = (s_fixed_g * s_fixed_g - n_fixed_g) / 4
    assert eig_prod_fixed_g == Fraction(-227, 4)

    # 4b. Balanced-Detector Port-Sum Self-Calibration & Unitary U^dagger A Return
    # Same two complete readings, different gains and signals.
    for component, drift, opposite in [
        (Fraction(0), Fraction(1, 4), (Fraction(1, 4), Fraction(1))),
        (Fraction(1, 2), Fraction(-1, 2), (Fraction(-7, 4), Fraction(2))),
    ]:
        signal = (component, component)
        two = homodyne_port_sum_self_calibration(signal, Fraction(1), drift)
        assert two["phase_readings"] == [(Fraction(1, 4), Fraction(1))] * 2
        assert two["recovered_A_single_shot"] == signal
        assert two["blind_calibrated_eps"] is None and two["recovered_A_blind"] is None
        three = homodyne_port_sum_self_calibration(signal, Fraction(1), drift, measure_opposite_phase=True)
        assert three["phase_readings"] == [*two["phase_readings"], opposite]
        assert three["blind_calibrated_eps"] == drift and three["recovered_A_blind"] == signal
    # Compute the ports from the field independently of the reconstruction.
    oscillator = Fraction(2)
    phases = [(oscillator, 0), (0, oscillator), (-oscillator, 0)]
    for real, imag in [(0, 0), (1, 1), (-2, 3), (1, -1)]:
        differences = []
        for bx, by in phases:
            plus = Fraction(5, 8) * ((real + bx)**2 + (imag + by)**2) + Fraction(3, 5)
            minus = Fraction(3, 8) * ((real - bx)**2 + (imag - by)**2) - Fraction(1, 8)
            differences.append(plus - minus)
        assert signal_from_three_differences(*differences, oscillator) == (real, imag)
    assert signal_from_three_differences(1,1,0,3) == (Fraction(1,12),)*2
    # Each port can have an additive error of at most one per shot.
    # Maximal error in the real quadrature leaves less freedom in the imaginary one.
    assert signal_from_three_differences(2, 2, -2, Fraction(1)) == (1, 1)
    assert signal_from_three_differences(-2, 2, -2, Fraction(1)) == (0, 2)
    eta = Fraction(1, 8)
    half = Fraction(1, 2)
    phases = [(Fraction(1), 0), (0, Fraction(1)), (Fraction(-1), 0)]
    flat = list(zip(phases, [(half, half)] * 3))
    saturated = [(phase, (value, value)) for phase, value in
                 zip(phases, (half + eta, half - eta, half - eta))]
    zero = (Fraction(0), Fraction(0))
    assert homodyne_baseline_ranges(zero, 0, saturated, eta) == ((0, 0), (0, 0))
    shifted = (eta, Fraction(0))
    baseline = -eta**2 / 2
    assert homodyne_baseline_ranges(shifted, 0, flat, eta) == ((baseline, baseline),) * 2
    for drift in (Fraction(-7, 8), 0, Fraction(7, 8)):
        assert homodyne_baseline_ranges(shifted, drift, saturated, eta) is None
    # Exact Pythagorean unitary U = (1/5) * [[3, 4i], [4i, 3]] (U * U^dagger == I_2):
    u_net: List[List[QComplex]] = [
        [(Fraction(3, 5), Fraction(0)), (Fraction(0), Fraction(4, 5))],
        [(Fraction(0), Fraction(4, 5)), (Fraction(3, 5), Fraction(0))],
    ]
    a_src_modes: List[QComplex] = [(Fraction(5, 2), Fraction(-3, 4)), (Fraction(-7, 5), Fraction(11, 10))]
    a_out_modes: List[QComplex] = [
        _qc_add(_qc_mul(u_net[r][0], a_src_modes[0]), _qc_mul(u_net[r][1], a_src_modes[1]))
        for r in range(2)
    ]

    lo_amp = Fraction(3)
    eps_drift = Fraction(-3, 20)  # -15% asymmetric photodiode gain drift
    rec_out_modes: List[QComplex] = []
    naive_bias_norm2 = Fraction(0)
    for m_idx in range(2):
        cal = homodyne_port_sum_self_calibration(a_out_modes[m_idx], lo_amp, eps_drift)
        assert cal["recovered_A_single_shot"] == a_out_modes[m_idx]
        assert cal["blind_calibrated_eps"] == eps_drift
        assert cal["recovered_A_blind"] == a_out_modes[m_idx]
        bias_c = cal["naive_complex_bias"]
        assert isinstance(bias_c, tuple) and _qc_norm2(bias_c) > 0
        naive_bias_norm2 += _qc_norm2(bias_c)
        rec_out_modes.append(cal["recovered_A_blind"])  # type: ignore[arg-type]

    # Invert unitary combiner a = U^dagger * A with 0 Gaussian-rational error:
    a_src_rec: List[QComplex] = [
        _qc_add(
            _qc_mul(_qc_conj(u_net[0][r]), rec_out_modes[0]),
            _qc_mul(_qc_conj(u_net[1][r]), rec_out_modes[1]),
        )
        for r in range(2)
    ]
    assert a_src_rec == a_src_modes

    # 4c. Sparse Coherence Phase-Loop Closure & Rank-2 Thermal Contamination Detection
    a_field5: List[QComplex] = [
        (Fraction(2), Fraction(1)),
        (Fraction(-1), Fraction(3)),
        (Fraction(3, 2), Fraction(-1, 2)),
        (Fraction(1), Fraction(-2)),
        (Fraction(-2, 3), Fraction(5, 3)),
    ]
    gamma_pure: List[List[QComplex]] = [
        [_qc_mul(a_field5[i], _qc_conj(a_field5[j])) for j in range(5)]
        for i in range(5)
    ]

    # Verify exact triple loop residual Gamma_{ij}*Gamma_{jk} - Gamma_{jj}*Gamma_{ik} == 0 across all 125 triples:
    zero_qc: QComplex = (Fraction(0), Fraction(0))
    for i in range(5):
        for j in range(5):
            for k in range(5):
                loop_res = _qc_add(
                    _qc_mul(gamma_pure[i][j], gamma_pure[j][k]),
                    _qc_mul(gamma_pure[j][j], gamma_pure[i][k]),
                    sign=-1,
                )
                assert loop_res == zero_qc

    # Sparse graph phase locking: disconnected E_split = {(0,1), (1,2)} sqcup {(3,4)} has 2 independent
    # U(1) gauges (e.g. rotating component {3,4} by i = (0, 1) leaves all E_split baselines identical),
    # whereas acquiring bridge baseline (2, 3) locks all 5 apertures to anchor a_0:
    rot_i: QComplex = (Fraction(0), Fraction(1))  # 90-degree U(1) phase shift on component {3, 4}
    a_split_gauge = [*a_field5[:3], _qc_mul(rot_i, a_field5[3]), _qc_mul(rot_i, a_field5[4])]
    for u_e, v_e in ((0, 1), (1, 2), (3, 4)):
        assert _qc_mul(a_split_gauge[u_e], _qc_conj(a_split_gauge[v_e])) == gamma_pure[u_e][v_e]
    # Bridge baseline (2, 3) distinguishes a_split_gauge from a_field5 and locks all 5 via spanning tree:
    assert _qc_mul(a_split_gauge[2], _qc_conj(a_split_gauge[3])) != gamma_pure[2][3]

    rec_tree = [zero_qc] * 5
    rec_tree[0] = a_field5[0]  # Supplied reference phase at aperture 0
    for prev_u, nxt_v in ((0, 1), (1, 2), (2, 3), (3, 4)):
        rec_tree[nxt_v] = _qc_div(gamma_pure[nxt_v][prev_u], _qc_conj(rec_tree[prev_u]))
    assert rec_tree == a_field5

    # Operator-reader transport duality tr(W * (M * Gamma * M^dagger)) == tr((M^dagger * W * M) * Gamma) on 2-port slice:
    g2_slice = [row[:2] for row in gamma_pure[:2]]
    m_opt: List[List[QComplex]] = [
        [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(0))],
        [(Fraction(0), Fraction(-1)), (Fraction(1), Fraction(2))],
    ]
    w_herm: List[List[QComplex]] = [
        [(Fraction(3), Fraction(0)), (Fraction(1), Fraction(-2))],
        [(Fraction(1), Fraction(2)), (Fraction(4), Fraction(0))],
    ]

    def qc_mat_mul(x: List[List[QComplex]], y: List[List[QComplex]]) -> List[List[QComplex]]:
        return [
            [_qc_add(_qc_mul(x[r][0], y[0][c]), _qc_mul(x[r][1], y[1][c])) for c in range(2)]
            for r in range(2)
        ]

    def qc_mat_dag(x: List[List[QComplex]]) -> List[List[QComplex]]:
        return [[_qc_conj(x[r][c]) for r in range(2)] for c in range(2)]

    g_out = qc_mat_mul(qc_mat_mul(m_opt, g2_slice), qc_mat_dag(m_opt))
    w_back = qc_mat_mul(qc_mat_mul(qc_mat_dag(m_opt), w_herm), m_opt)
    tr_state = _qc_add(qc_mat_mul(w_herm, g_out)[0][0], qc_mat_mul(w_herm, g_out)[1][1])
    tr_reader = _qc_add(qc_mat_mul(w_back, g2_slice)[0][0], qc_mat_mul(w_back, g2_slice)[1][1])
    assert tr_state == tr_reader and tr_state[1] == 0

    # Cauchy-Schwarz holds also for this rank-two sum. The three-port
    # identity below distinguishes it from a single coherent field.
    b_therm: List[QComplex] = [
        (Fraction(1), Fraction(0)),
        (Fraction(1), Fraction(1)),
        (Fraction(0), Fraction(2)),
        (Fraction(-1), Fraction(1)),
        (Fraction(2), Fraction(0)),
    ]
    gamma_mixed: List[List[QComplex]] = [
        [
            _qc_add(gamma_pure[i][j], _qc_mul(b_therm[i], _qc_conj(b_therm[j])))
            for j in range(5)
        ]
        for i in range(5)
    ]
    pairwise_cs_all_valid = all(
        _qc_norm2(gamma_mixed[i][j]) <= gamma_mixed[i][i][0] * gamma_mixed[j][j][0]
        for i in range(5)
        for j in range(5)
    )
    assert pairwise_cs_all_valid
    loop_res_012 = _qc_add(
        _qc_mul(gamma_mixed[0][1], gamma_mixed[1][2]),
        _qc_mul(gamma_mixed[1][1], gamma_mixed[0][2]),
        sign=-1,
    )
    assert loop_res_012 != zero_qc

    return {
        "xg_eigenvalue_product_cotransported": int(eig_prod_2d),
        "xg_eigenvalue_product_fixed_G": str(eig_prod_fixed_g),
        "homodyne_blind_calibrated_eps": str(eps_drift),
        "homodyne_naive_bias_norm2": str(naive_bias_norm2),
        "homodyne_port_sum_error": 0,
        "coherence_pure_triples_verified": 125,
        "coherence_thermal_loop_residual_012": (str(loop_res_012[0]), str(loop_res_012[1])),
    }


def verify_higgs_yukawa_pin_repair_and_chiral_turyn_golay24() -> Dict[str, object]:
    """Verify symplectic C_7^2 = -I_128 -> C_pin^2 = -I_256 across 8/8 pins, [9,5,3] H_9 horizon,
    and Chiral Turyn (FOR, AFT, UN) [8,4,4] -> [24,12,8] Extended Binary Golay (2325 + 1771 = 4096)."""
    # 5A. Symplectic charge-conjugation anti-involution on F_2^7 vs F_2^8 pin-seat repair:
    for w7 in range(128):
        s1 = -1 if (_popcount(w7) & 1) else 1
        w7_flip = 0x7F ^ w7
        s2 = -1 if (_popcount(w7_flip) & 1) else 1
        assert (w7_flip ^ 0x7F) == w7 and (s1 * s2) == -1  # C_7^2 == -I_128!

    # Naive global weight parity on F_2^8 breaks quaternionic sign to +I_256:
    for w8 in range(256):
        s1 = -1 if (_popcount(w8) & 1) else 1
        s2 = -1 if (_popcount(0xFF ^ w8) & 1) else 1
        assert (s1 * s2) == +1  # Broken!

    # Pin-localized parity bit (w8 >> pin) & 1 restores C_pin^2 == -I_256 across all 8/8 pins:
    repaired_pins = 0
    for pin in range(8):
        ok_pin = True
        for w8 in range(256):
            s1 = -1 if ((w8 >> pin) & 1) else 1
            w8_flip = 0xFF ^ w8
            s2 = -1 if ((w8_flip >> pin) & 1) else 1
            if (0xFF ^ w8_flip) != w8 or (s1 * s2) != -1:
                ok_pin = False
                break
        assert ok_pin
        repaired_pins += 1
    assert repaired_pins == 8

    # Four parity rows on nine positions. The last label is 15.
    h9_cols = (1, 2, 3, 4, 5, 6, 7, 8, 15)
    # Compute exact F_2^4 XOR syndrome:
    c953 = []
    for w9 in range(512):
        syn4 = 0
        for i in range(9):
            if (w9 >> i) & 1:
                syn4 ^= h9_cols[i]
        if syn4 == 0:
            c953.append(w9)
    assert len(c953) == 32
    assert min(_popcount(w) for w in c953 if w != 0) == 3

    # 5B. Chiral Turyn (FOR, AFT, UN) Glue Lifting [8,4,4] (16) -> Extended Golay [24,12,8] (4,096):
    def cyclic_ext8(poly7: int) -> List[int]:
        sub7 = {0}
        for k in range(4):
            g = (poly7 << k) & 0x7F
            sub7 |= {c ^ g for c in list(sub7)}
        return sorted(c | ((_popcount(c) & 1) << 7) for c in sub7)

    e_left = cyclic_ext8(0b1011)   # 1 + x + x^3 extended at bit 7
    e_right = cyclic_ext8(0b1101)  # 1 + x^2 + x^3 extended at bit 7
    assert len(e_left) == 16 and len(e_right) == 16
    assert sorted(set(e_left) & set(e_right)) == [0x00, 0xFF]

    golay24: List[int] = []
    wt_enum: Dict[int, int] = {}
    for a in e_left:
        for b in e_left:
            for x in e_right:
                y_for = a ^ x
                y_aft = b ^ x
                y_un = a ^ b ^ x
                # Verify O(1) glue recovery x == FOR ^ AFT ^ UN, a == FOR ^ x, b == AFT ^ x:
                assert (y_for ^ y_aft ^ y_un) == x
                w24 = y_for | (y_aft << 8) | (y_un << 16)
                golay24.append(w24)
                wt = _popcount(w24)
                wt_enum[wt] = wt_enum.get(wt, 0) + 1

    assert len(golay24) == 4_096
    assert len(set(golay24)) == 4_096
    assert wt_enum == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}

    # Build 12x24 F_2 generator / parity-check basis of self-dual Golay [24,12,8] to evaluate syndromes in O(1):
    basis12: List[int] = []
    piv_map: Dict[int, int] = {}
    for w in golay24:
        cur = w
        for p_bit, p_vec in piv_map.items():
            if (cur >> p_bit) & 1:
                cur ^= p_vec
        if cur != 0:
            lsb = (cur & -cur).bit_length() - 1
            piv_map[lsb] = cur
            basis12.append(w)
        if len(basis12) == 12:
            break
    assert len(basis12) == 12
    # Verify self-duality: every basis vector has doubly-even weight and even overlap with all 12 basis vectors:
    for u in basis12:
        assert _popcount(u) % 4 == 0
        for v in basis12:
            assert (_popcount(u & v) & 1) == 0

    def golay_syn12(v24: int) -> int:
        s12 = 0
        for idx_b, h_row in enumerate(basis12):
            if _popcount(v24 & h_row) & 1:
                s12 |= 1 << idx_b
        return s12

    # Enumerate all <= 3-bit error patterns: 1 + 24 + 276 + 2024 = 2,325 distinct syndromes!
    sphere3_syns: Dict[int, int] = {0: 0}
    for i in range(24):
        e1 = 1 << i
        sphere3_syns[golay_syn12(e1)] = e1
        for j in range(i + 1, 24):
            e2 = e1 | (1 << j)
            sphere3_syns[golay_syn12(e2)] = e2
            for k in range(j + 1, 24):
                e3 = e2 | (1 << k)
                sphere3_syns[golay_syn12(e3)] = e3
    assert len(sphere3_syns) == 2_325
    # Two distinct tetrads with the same syndrome must be disjoint
    # by distance eight. Check the entire partition, not just one tie.
    sextets: Dict[int, int] = {}
    for positions in combinations(range(24),4):
        tet = sum(1 << j for j in positions)
        syn = golay_syn12(tet)
        previous = sextets.get(syn,0)
        assert syn not in sphere3_syns and not (previous & tet)
        sextets[syn] = previous | tet
    assert len(sextets)+len(sphere3_syns) == 1<<len(basis12)
    assert all(union==(1<<24)-1 for union in sextets.values())

    return {
        "c7_quaternionic_sign": -1,
        "c8_naive_weight_sign_broken": +1,
        "c8_pin_localized_repaired_pins": f"{repaired_pins}/8",
        "h9_horizon_953_codewords": len(c953),
        "turyn_golay24_codewords": len(golay24),
        "turyn_golay24_octads": wt_enum[8],
        "golay24_unique_sphere3_syndromes": len(sphere3_syns),
        "golay24_sextet_tie_cosets": len(sextets),
        "sextet_disjoint_tetrads_per_coset": 24//4,
    }


def run_all_verifications() -> Dict[str, object]:
    if not __debug__:
        raise RuntimeError("Run without Python optimization to execute the verification assertions.")
    t0 = time.perf_counter_ns()
    sec1 = verify_symplectic_pauli_boson_fermion_isometry()
    sec2 = verify_infinite_fock_bose_fermi_syndrome_equivalence()
    sec3 = verify_steane_chiral_kernel_and_puncture_residual()
    sec4 = verify_spin1_homodyne_and_coherence_loops()
    sec5 = verify_higgs_yukawa_pin_repair_and_chiral_turyn_golay24()
    elapsed_ns = time.perf_counter_ns() - t0
    whole, fraction = divmod(elapsed_ns, 1_000_000)
    return {
        "demonstrator": "boson_fermion_stabilizer_and_symplectic_pauli",
        "elapsed_ns": elapsed_ns,
        "elapsed_ms": f"{whole}.{fraction:06d}",
        "section_1_symplectic_pauli_isometry": sec1,
        "section_2_infinite_fock_bose_fermi": sec2,
        "section_3_steane_chiral_and_puncture": sec3,
        "section_4_spin1_homodyne_and_coherence": sec4,
        "section_5_higgs_pin_and_turyn_golay24": sec5,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Symplectic 4-qubit Pauli isometry, wrapped Bose-Fermi thermometry, pinned-code, homodyne & Chiral Turyn Golay [24,12,8]."
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON verification report.")
    parser.add_argument("--check-steane-table", type=Path, metavar="TEX",
                        help="Compare the Steane parity contrasts and counts with the E2 letter.")
    args = parser.parse_args(argv)

    report = run_all_verifications()
    if args.check_steane_table:
        source = args.check_steane_table.read_text(encoding="utf-8")
        label = r"\label{tab:steane_fock}"
        if source.count(label) != 1:
            parser.error("expected one labelled Steane cutoff table")
        # The table gives the contrast, including the infinite row.
        # Two values can print the same decimal error yet predict
        # different signed averages under the next change of cutoff.
        table = source.split(label)[1].split(r"\end{table}",1)[0]
        body = "\n".join(line.split("%",1)[0] for line in table.splitlines())
        rows = [row.strip() for row in body.splitlines() if "&" in row]
        if not rows or re.findall(r"\\bar n=(\d+(?:/\d+)?)",rows[0]) != ["1/2","1","2"]:
            parser.error("unexpected mean occupations in the Steane table")
        expected = report["section_2_infinite_fock_bose_fermi"]["steane_contrasts"]
        seen = set()
        for row in rows[1:]:
            cells = [v.strip() for v in row.removesuffix(r"\\").split("&")]
            if len(cells)!=6 or not row.endswith(r"\\"):
                parser.error("expected six columns in each Steane row")
            states = "infinite" if cells[0] == r"$\infty$" else int(cells[0].strip("$"))
            count = "8 products" if states=="infinite" else f"{states**7:,}".replace(",","{,}")
            if cells[1] != count:
                parser.error(f"incorrect Steane count for {states}")
            if states in seen or cells[3:] != [f"${v}$" for v in expected.get(states,())]:
                parser.error(f"incorrect or repeated Steane contrast row for {states}")
            seen.add(states)
        if seen != set(expected):
            parser.error("missing Steane cutoff rows")
    if args.json:
        print(json.dumps(report, indent=2))
        return 0

    s1 = report["section_1_symplectic_pauli_isometry"]
    s2 = report["section_2_infinite_fock_bose_fermi"]
    s3 = report["section_3_steane_chiral_and_puncture"]
    s4 = report["section_4_spin1_homodyne_and_coherence"]
    s5 = report["section_5_higgs_pin_and_turyn_golay24"]
    assert isinstance(s1, dict) and isinstance(s2, dict) and isinstance(s3, dict) and isinstance(s4, dict) and isinstance(s5, dict)
    print("SYMPLECTIC PAULIS, BOSE THERMOMETRY, PINNED-CODE, HOMODYNE & TURYN GOLAY [24,12,8]")
    print("=" * 84)
    print(
        f"1. Symplectic 256-Pauli U_T  : cols={s1['T_columns']} (T^6=I, (T^2+T+I)^2=0); "
        f"120 Lambda^2 {s1['antisym_ramanujan_ranks']} vs 105 V_0 {s1['sym2_nonzero_v0_ranks']} -> diff (1,4,2,8); -6 S^3 -> 9 fixed"
    )
    print(
        f"2. Bose-Fermi & Mod-L Thermo : Z_s^B = Z_s^F prod(1-q^2)^(-1) ([7,4,3] P(0)={s2['hamming_743_p0']}); "
        f"{s2['wrapped_thermometry_checks']} wrapped count and detector settings"
    )
    for a,b,c,x in s2["shared_column_even_three_five_fugacity"]:
        print(f"   Shared column, even then 3 and 5 states: {a}, {b}, {c} give fugacity {x}.")
    print(
        f"3. The chart and deleted position first return together after {s3['joint_chart_period']} steps. "
        f"Deleted labels in the two alignments: {s3['omitted_labels_by_alignment']}. "
        f"Zero contrast on {s3['em18d0_zero_contrast_marginals']} smaller selections, "
        f"unit contrast on {s3['em18d0_unit_contrast_dual_quads']} four-seat sets."
    )
    print(
        f"4. Spin-1, Homodyne & Loops  : fixed-G -5->{s4['xg_eigenvalue_product_fixed_G']}; blind eps={s4['homodyne_blind_calibrated_eps']} "
        f"(err {s4['homodyne_naive_bias_norm2']} -> 0); thermal R_012={s4['coherence_thermal_loop_residual_012']}"
    )
    print(
        f"5. Higgs Pin & Turyn [24,12] : C_pin^2=-I_256 ({s5['c8_pin_localized_repaired_pins']} pins), H_9={s5['h9_horizon_953_codewords']}; "
        f"Golay24={s5['turyn_golay24_codewords']} (759 octads, {s5['golay24_unique_sphere3_syndromes']} <=3b + {s5['golay24_sextet_tie_cosets']} sextets)"
    )
    print("-" * 84)
    print(f"[PASS] Verified in {report['elapsed_ms']} ms.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
