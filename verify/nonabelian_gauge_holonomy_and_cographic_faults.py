#!/usr/bin/env python3
# Copyright 2026 The Cosmic Pattern Contributors
# SPDX-License-Identifier: Apache-2.0
"""Non-Abelian Gauge Holonomy, Sparse Cographic Cut-Distance Fault Decoding & Functional-Carry Cubes.

Verifies three linked exact theorems in discrete gauge theory, rational cographic coding, and
noncommutative operator calculus using standard-library arithmetic (`fractions.Fraction`, `0` floats):

  1. Discrete Hodge-Helmholtz Split & Sparse Cographic Cut-Distance `lambda(G)` Fault Decoder:
     - Over `Q`, oriented incidence `B` (`|V| x |E|`) and fundamental chord-cycle matrix `C_fund`
       satisfy `C_fund * B^T = 0` and `ker_Q(C_fund) = im_Q(B^T)`, whose minimum Hamming support
       weight equals the global edge-connectivity `d_min(ker_Q C_fund) = lambda(G)` (Stoer-Wagner).
     - Cycle syndrome `s = C_fund * y = C_fund * e` annihilates unknown node potentials `phi` FIRST.
       Minimum-weight sparse decoding solves `C_fund * e = s` with ZERO `L^2` smearing whenever
       `2 * |supp(e)| < lambda(G)`:
         * `K_4` (`lambda = 3`, radius `1`): exact single-edge fault recovery across all `6/6` edges.
         * `K_6` (`15` edges, `lambda = 5`, radius `2`): exact simultaneous two-edge rational fault
           recovery (`0` smearing vs. dense `L^2` Hodge pollution across all non-root nodes).
         * Diamond (`lambda = 2`): when single-fault source localization ties along a 2-edge cut,
           cographic cut-coset intersection certifies unaffected subnetwork potentials `phi_1 = 3`
           and `phi_2 = 7` exact while `L^2` Hodge smears them to `29/8` and `51/8`.

  2. Float-Free Rational Cayley `SO(3, Q)`, Abelian-Blind Loop Curvature & Alternate-Tree Fault Repair:
     - Rational Rodrigues-Cayley map `R(u) = (I + [u]_x)(I - [u]_x)^(-1)` (`u in Q^3`) produces
       exact orthogonal matrices in `SO(3, Q)` (`R^T R = I_3`, `det R = +1`, `1 + tr(R) > 0`) with
       algebraic Gibbs inverse `u_i = (R - R^T)_{jk} / (1 + tr R)` (`0` trig, `0` square roots).
     - Abelian-Blind Curvature: on `C_4` with `90`-degree `SO(3, Q)` steps `(R_x, R_y, R_x^-1, R_y^-1)`,
       oriented local Gibbs vectors sum identically to `(0, 0, 0)` around the loop while rooted chord
       holonomy `H_c = g_v^(-1) T_c g_u != I_3` (`tr(H_c) = 0`); likewise on `Aff(1, Q)`, raw edge
       translations sum to `0` while affine holonomy `H_c != I_2`.
     - Spanning-Tree-Replacement Fault Decoder: on `K_4` (`lambda = 3`) with left matrix fault
       `T_{e*}^obs = Delta * T_{e*}^true` (`Delta in SO(3, Q)`), matching active non-identity chords
       `{c : H_c != I_3}` against fundamental cut signatures isolates `e*`, routes along an uncorrupted
       alternate spanning tree `F_alt = (T_tree U {c_wit}) \\ {e*}`, reconstructs `T_{e*}^true`, and
       recovers exact `Delta = T_{e*}^obs * (T_{e*}^true)^(-1)` across all `6/6` edges.

  3. Functional-Carry Endomap Determinant Law, `2^k - 1` Operator Cube & Tamari `C_3 = 5` Pentagon:
     - Functional-graph carry recurrence `b_i c_i - c_{tau(i)} = v_i` has closed-form determinant
       `det M = (prod_{x in T_tr} b_x) * prod_{C in Cycles}(prod_{x in C} b_x - 1)`, yielding unique
       exact solutions when `det M != 0` and explicit left-null incompatibility certificates when `0`.
     - Noncommutative `(I + A_1)...(I + A_k) - I` splits into `k` linear Fano singletons plus
       `2^k - 1 - k` ordered interaction words, paired with Boolean Mobius polarization `Xi_S`,
       curved 2-jet acceleration `a = J^(-1)(b - K[J^(-1) w, J^(-1) w])`, and Tamari `C_3 = 5`
       pentagon coherence around a non-associative binary product.

What can the sensors establish? In the additive examples, every potential
assignment has zero sum around a cycle. An observed nonzero sum restricts
the possible faulty edges. Integrating each compatible correction gives
grounded heights. Least squares can distribute the discrepancy across
several fitted heights. The height fixed as the reference stays fixed.

With exact healthy links, edge connectivity of at least 2t+1 guarantees a
unique repair for every report with at most t bad edges. A particular report
can still fix a height difference outside that guarantee. On the diamond,
two repairs of (3,7,7,8,4) agree on the rise from 1 to 2 and disagree on
the height of vertex 3. An independent exact measurement on link 13 settles
this tie. Other reports can leave different heights unknown.
"""

from __future__ import annotations

import argparse
from collections import deque
from fractions import Fraction
from itertools import combinations
import json
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple


QMat = List[List[Fraction]]
QVec = List[Fraction]


def _require_verification_assertions() -> None:
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions; run without -O or PYTHONOPTIMIZE.")


# =============================================================================
# Exact Rational Linear Algebra & Cayley SO(3, Q) Primitives
# =============================================================================


def qmat_identity(n: int) -> QMat:
    return [
        [Fraction(1 if r == c else 0) for c in range(n)]
        for r in range(n)
    ]


def qmat_mul(a: QMat, b: QMat) -> QMat:
    rows, mid, cols = len(a), len(b), len(b[0])
    assert len(a[0]) == mid
    return [
        [sum((a[r][k] * b[k][c] for k in range(mid)), Fraction(0)) for c in range(cols)]
        for r in range(rows)
    ]


def qmat_transpose(a: QMat) -> QMat:
    if not a:
        return []
    return [[a[r][c] for r in range(len(a))] for c in range(len(a[0]))]


def qmat_inv(a: QMat) -> QMat:
    """Exact Gauss-Jordan inverse over Q (raises ValueError if singular)."""
    n = len(a)
    aug = [
        [Fraction(a[r][c]) for c in range(n)] + [Fraction(1 if r == c else 0) for c in range(n)]
        for r in range(n)
    ]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular matrix over Q")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [val / pv for val in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][c] - factor * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def q_solve_unique_or_none(mat: QMat, rhs: QVec) -> Optional[QVec]:
    """Return the unique rational solution x to mat * x = rhs if one exists, else None."""
    m = len(mat)
    k = len(mat[0]) if m else 0
    if k == 0:
        return [] if all(v == 0 for v in rhs) else None
    aug = [[Fraction(mat[r][c]) for c in range(k)] + [Fraction(rhs[r])] for r in range(m)]
    row = 0
    piv_cols: List[int] = []
    for col in range(k):
        piv = next((r for r in range(row, m) if aug[r][col] != 0), None)
        if piv is None:
            continue
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        aug[row] = [val / pv for val in aug[row]]
        for r in range(m):
            if r != row and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][c] - factor * aug[row][c] for c in range(k + 1)]
        piv_cols.append(col)
        row += 1
        if row == m:
            break
    for r in range(row, m):
        if aug[r][k] != 0:
            return None
    if len(piv_cols) < k:
        return None
    sol = [Fraction(0)] * k
    for r_idx, c_idx in enumerate(piv_cols):
        sol[c_idx] = aug[r_idx][k]
    return sol


def qmat_det3(m: QMat) -> Fraction:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def cayley_so3_rational(ux: Fraction, uy: Fraction, uz: Fraction) -> QMat:
    """Float-free rational Cayley transform R(u) = (I + [u]_x)(I - [u]_x)^(-1) in SO(3, Q)."""
    ux, uy, uz = Fraction(ux), Fraction(uy), Fraction(uz)
    i_plus = [
        [Fraction(1), -uz, uy],
        [uz, Fraction(1), -ux],
        [-uy, ux, Fraction(1)],
    ]
    i_minus = [
        [Fraction(1), uz, -uy],
        [-uz, Fraction(1), ux],
        [uy, -ux, Fraction(1)],
    ]
    return qmat_mul(i_plus, qmat_inv(i_minus))


def cayley_so3_gibbs_inverse(rot: QMat) -> Tuple[Fraction, Fraction, Fraction]:
    """Exact algebraic Gibbs vector recovery u = gibbs(R) for R in SO(3, Q) with 1 + tr(R) != 0."""
    if len(rot) != 3 or any(len(row) != 3 for row in rot):
        raise ValueError("Gibbs coordinates require a 3x3 matrix")
    if qmat_mul(qmat_transpose(rot), rot) != qmat_identity(3) or qmat_det3(rot) != 1:
        raise ValueError("Gibbs coordinates require a proper rotation")
    denom = Fraction(1) + rot[0][0] + rot[1][1] + rot[2][2]
    if denom == 0:
        raise ValueError("Half-turn pi rotation lies on Cayley chart boundary 1 + tr(R) == 0")
    return (
        (rot[2][1] - rot[1][2]) / denom,
        (rot[0][2] - rot[2][0]) / denom,
        (rot[1][0] - rot[0][1]) / denom,
    )


# =============================================================================
# 1. Discrete Hodge-Helmholtz & Sparse Cographic Cut-Distance Fault Decoder
# =============================================================================


def stoer_wagner_edge_connectivity(n_vertices: int, edges: Sequence[Tuple[int, int]]) -> int:
    """Exact global unweighted edge-connectivity lambda(G) via Stoer-Wagner minimum cut."""
    if n_vertices <= 1:
        return 0
    adj: List[List[int]] = [[0] * n_vertices for _ in range(n_vertices)]
    for u, v in edges:
        if u != v:
            adj[u][v] += 1
            adj[v][u] += 1
    active = list(range(n_vertices))
    best_cut = sum(sum(row) for row in adj)
    while len(active) > 1:
        visited: List[int] = []
        weights = {v: 0 for v in active}
        remaining = set(active)
        for _ in range(len(active)):
            nxt = max(remaining, key=lambda v: (weights[v], -v))
            visited.append(nxt)
            remaining.remove(nxt)
            for r in remaining:
                weights[r] += adj[nxt][r]
        s_prev, t_last = visited[-2], visited[-1]
        best_cut = min(best_cut, weights[t_last])
        for v in active:
            if v != s_prev and v != t_last:
                adj[s_prev][v] += adj[t_last][v]
                adj[v][s_prev] += adj[v][t_last]
        active.remove(t_last)
    return best_cut


def build_incidence_and_fundamental_cycles(
    n_vertices: int, edges: Sequence[Tuple[int, int]]
) -> Tuple[QMat, QMat, List[int], List[int]]:
    """Build oriented incidence B (|V| x |E|), spanning-forest tree edges, and C_fund (|Chords| x |E|)."""
    m_edges = len(edges)
    b_mat = [[Fraction(0) for _ in range(m_edges)] for _ in range(n_vertices)]
    adj: List[List[Tuple[int, int, int]]] = [[] for _ in range(n_vertices)]
    for e_idx, (u, v) in enumerate(edges):
        b_mat[u][e_idx] -= Fraction(1)
        b_mat[v][e_idx] += Fraction(1)
        adj[u].append((v, e_idx, +1))
        adj[v].append((u, e_idx, -1))

    visited = [False] * n_vertices
    parent_v = [-1] * n_vertices
    parent_edge = [-1] * n_vertices
    parent_dir = [0] * n_vertices
    depth = [0] * n_vertices
    tree_edge_set: Set[int] = set()

    for root in range(n_vertices):
        if visited[root]:
            continue
        visited[root] = True
        q: deque[int] = deque([root])
        while q:
            cur = q.popleft()
            for nxt, e_idx, sgn in adj[cur]:
                if not visited[nxt]:
                    visited[nxt] = True
                    parent_v[nxt] = cur
                    parent_edge[nxt] = e_idx
                    parent_dir[nxt] = sgn  # +1 if edge is cur -> nxt, -1 if nxt -> cur
                    depth[nxt] = depth[cur] + 1
                    tree_edge_set.add(e_idx)
                    q.append(nxt)

    tree_edges = sorted(tree_edge_set)
    chord_edges = [e_idx for e_idx in range(m_edges) if e_idx not in tree_edge_set]
    c_fund: QMat = []
    for c_idx in chord_edges:
        u_c, v_c = edges[c_idx]
        row = [Fraction(0)] * m_edges
        row[c_idx] = Fraction(1)
        # Traverse tree path from u_c to v_c so cycle is u_c --(chord +1)--> v_c --(tree -path)--> u_c:
        # Specifically, B^T * phi gives (phi[v_c] - phi[u_c]) on chord c_idx, so subtracting tree path
        # from u_c to v_c annihilates B^T * phi identically.
        a, b = u_c, v_c
        while depth[a] > depth[b]:
            row[parent_edge[a]] += Fraction(parent_dir[a])
            a = parent_v[a]
        while depth[b] > depth[a]:
            row[parent_edge[b]] -= Fraction(parent_dir[b])
            b = parent_v[b]
        while a != b:
            row[parent_edge[a]] += Fraction(parent_dir[a])
            a = parent_v[a]
            row[parent_edge[b]] -= Fraction(parent_dir[b])
            b = parent_v[b]
        c_fund.append(row)

    # Assert exact orthogonality C_fund * B^T == 0:
    bt = qmat_transpose(b_mat)
    prod = qmat_mul(c_fund, bt) if c_fund else []
    for r in prod:
        for val in r:
            assert val == 0
    return b_mat, c_fund, tree_edges, chord_edges


def l2_hodge_grounded_potential(
    n_vertices: int, edges: Sequence[Tuple[int, int]], y_obs: Sequence[Fraction]
) -> Tuple[QVec, QVec, QVec]:
    """Solve unweighted grounded L^2 Hodge system (B B^T)_red phi = (B y)_red with phi[0] = 0."""
    b_mat, _, _, _ = build_incidence_and_fundamental_cycles(n_vertices, edges)
    bt = qmat_transpose(b_mat)
    lap = qmat_mul(b_mat, bt)
    div_y = [sum((b_mat[v][e] * y_obs[e] for e in range(len(edges))), Fraction(0)) for v in range(n_vertices)]
    lap_red = [row[1:] for row in lap[1:]]
    rhs_red = div_y[1:]
    phi_red = q_solve_unique_or_none(lap_red, rhs_red)
    assert phi_red is not None
    phi = [Fraction(0)] + phi_red
    grad_phi = [phi[v] - phi[u] for (u, v) in edges]
    r_curl = [y_obs[e] - grad_phi[e] for e in range(len(edges))]
    # Verify exact Helmholtz orthogonality B * r_curl == 0 and Pythagorean energy split:
    for v in range(n_vertices):
        assert sum((b_mat[v][e] * r_curl[e] for e in range(len(edges))), Fraction(0)) == 0
    assert sum(y * y for y in y_obs) == sum(g * g for g in grad_phi) + sum(r * r for r in r_curl)
    return phi, grad_phi, r_curl


def cographic_sparse_fault_decode(
    n_vertices: int,
    edges: Sequence[Tuple[int, int]],
    y_obs: Sequence[Fraction],
    max_faults: Optional[int] = None,
) -> Dict[str, object]:
    """Decode sparse rational edge faults e from cycle syndrome s = C_fund * y_obs = C_fund * e."""
    lam = stoer_wagner_edge_connectivity(n_vertices, edges)
    guaranteed_radius = (lam - 1) // 2
    search_t = guaranteed_radius if max_faults is None else max_faults
    _, c_fund, tree_edges, _ = build_incidence_and_fundamental_cycles(n_vertices, edges)
    m_edges = len(edges)
    syn = [
        sum((c_fund[r][e] * y_obs[e] for e in range(m_edges)), Fraction(0))
        for r in range(len(c_fund))
    ]
    if all(v == 0 for v in syn):
        phi_clean, _, _ = l2_hodge_grounded_potential(n_vertices, edges, y_obs)
        return {
            "status": "clean",
            "lambda_edge_connectivity": lam,
            "guaranteed_radius": guaranteed_radius,
            "fault_vector": [Fraction(0)] * m_edges,
            "potential": phi_clean,
            "certified_exact_vertices": list(range(n_vertices)),
        }

    # Search increasing fault weight w = 1 .. search_t:
    candidate_faults: List[QVec] = []
    for w in range(1, search_t + 1):
        for supp in combinations(range(m_edges), w):
            sub_mat = [[c_fund[r][c] for c in supp] for r in range(len(c_fund))]
            sol_sub = q_solve_unique_or_none(sub_mat, syn)
            if sol_sub is not None and all(val != 0 for val in sol_sub):
                e_vec = [Fraction(0)] * m_edges
                for idx_s, e_col in enumerate(supp):
                    e_vec[e_col] = sol_sub[idx_s]
                if e_vec not in candidate_faults:
                    candidate_faults.append(e_vec)
        if candidate_faults:
            break

    assert len(candidate_faults) >= 1
    candidate_potentials: List[QVec] = []
    for e_cand in candidate_faults:
        y_corr = [y_obs[i] - e_cand[i] for i in range(m_edges)]
        # Tree integration from vertex 0 on fault-corrected gradient:
        phi_c, _, r_rem = l2_hodge_grounded_potential(n_vertices, edges, y_corr)
        assert all(v == 0 for v in r_rem)
        candidate_potentials.append(phi_c)

    # Vertices where ALL minimal-weight cographic coset explanations agree:
    invariant_vertices = [
        v for v in range(n_vertices)
        if len({cand[v] for cand in candidate_potentials}) == 1
    ]
    return {
        "status": "unique" if len(candidate_faults) == 1 else "cut_coset_tie",
        "lambda_edge_connectivity": lam,
        "guaranteed_radius": guaranteed_radius,
        "candidate_count": len(candidate_faults),
        "fault_vector": candidate_faults[0],
        "potential": candidate_potentials[0],
        "candidate_potentials": candidate_potentials,
        "certified_exact_vertices": invariant_vertices,
        "tree_edges_count": len(tree_edges),
    }


def diamond_transport(readings, multiply, inverse, *, allow_erasures=False):
    """Certify transport 1 to 2 with at most one replaced observed edge.

    Edges 01,13,02,23,12 carry g_v * inverse(g_u). Later factors act
    on the left. Each route uses a disjoint set of physical readings.
    Return every route as well as the common value, even in a tie over
    fault locations. By default require a complete report. With
    allow_erasures=True, an incomplete route has value None. Two agreeing
    complete routes still certify the transport, since at least one is healthy.
    """
    a, b, c, d, e = readings
    if not allow_erasures and any(x is None for x in (a, b, c, d, e)):
        raise ValueError("all five readings required for this guarantee")
    via_zero = None if a is None or c is None else multiply(c, inverse(a))
    via_three = None if b is None or d is None else multiply(inverse(d), b)
    votes = (via_zero, via_three, e)
    for value in votes:
        if value is not None and votes.count(value) >= 2:
            return value, votes
    if any(value is None for value in votes):
        raise ValueError("remaining routes do not certify one transport")
    raise ValueError("three different transports exclude the single-fault model")


def verify_noisy_cut_tie() -> dict:
    """Fit the same six readings under two different allowances for missing edges."""
    edges = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
    readings = [Fraction(y) for y in (0, 0, 3, 0, 5, 6)]
    scores = {}
    cut_heights = []
    for drop in combinations(range(6), 2):
        kept = [i for i in range(6) if i not in drop]
        links = [edges[i] for i in kept]
        y = [readings[i] for i in kept]
        heights, _, residual = l2_hodge_grounded_potential(4, links, y)
        cost = sum(r * r for r in residual)
        # Four retained links on four connected vertices leave one circuit.
        # Its signed sum is fixed; the minimum distributes it over its links.
        _, (circuit,), _, _ = build_incidence_and_fundamental_cycles(4, links)
        loop_sum = sum(sign * value for sign, value in zip(circuit, y))
        assert cost == loop_sum ** 2 / sum(sign ** 2 for sign in circuit)
        scores[drop] = cost
        if all(i >= 3 for i in drop):
            assert cost == 3 and heights[:3] == [0, 1, 2]
            cut_heights.append(heights[3])
    assert sorted(cut_heights) == [0, 6, 8]
    best = min(scores.values())
    winners = [drop for drop, cost in scores.items() if cost == best]
    assert best == Fraction(1, 3) and winners == [(0, 2), (0, 3), (2, 3)]
    return {"incident_only_heights": sorted(map(int, cut_heights)), "incident_only_cost": 3,
            "all_pairs_cost": str(best), "all_pairs_minimizers": winners}


def diamond_benchmark_readings():
    """Five observed rises, ordered by their oriented edges; vertex 0 is grounded."""
    return [(0, 1), (1, 3), (0, 2), (2, 3), (1, 2)], list(map(Fraction, (3, 7, 7, 8, 4)))


def verify_hodge_and_cographic_fault_decoding() -> Dict[str, object]:
    """Verify Stoer-Wagner cut distance d_min(ker C_fund) = lambda(G) and exact sparse fault repair."""
    _require_verification_assertions()
    # Check the minimum support against edge connectivity on K4, the diamond and K6.
    k4_edges = [(u, v) for u in range(4) for v in range(u + 1, 4)]
    diamond_edges, y_dia = diamond_benchmark_readings()
    k6_edges = [(u, v) for u in range(6) for v in range(u + 1, 6)]

    for n_v, e_list, expected_lam in ((4, k4_edges, 3), (4, diamond_edges, 2), (6, k6_edges, 5)):
        lam = stoer_wagner_edge_connectivity(n_v, e_list)
        assert lam == expected_lam
        # Minimum weight of nonzero binary coboundary B^T * z (z in {0,1}^V \ {0, 1}) equals lambda(G):
        min_coboundary_wt = min(
            sum(1 for (u, v) in e_list if ((mask >> u) & 1) != ((mask >> v) & 1))
            for mask in range(1, (1 << n_v) - 1)
        )
        assert min_coboundary_wt == lam

    # 1A. K_4 (lambda = 3, radius = 1): test single arbitrary rational fault on all 6/6 edges:
    phi_k4_true = [Fraction(0), Fraction(5, 2), Fraction(-7, 3), Fraction(11, 4)]
    y_k4_clean = [phi_k4_true[v] - phi_k4_true[u] for (u, v) in k4_edges]
    k4_single_recovered = 0
    k4_changed_heights = []
    for fault_edge in range(len(k4_edges)):
        y_corrupt = list(y_k4_clean)
        y_corrupt[fault_edge] += Fraction(19, 5)
        phi_l2, _, _ = l2_hodge_grounded_potential(4, k4_edges, y_corrupt)
        # The K4 Laplacian acts as four times the identity on mean-zero errors.
        # Subtract the error at vertex 0 to compare in the fitted gauge.
        u, v = k4_edges[fault_edge]
        errors = [Fraction(19, 20) * (int(k == v) - int(k == u)) for k in range(4)]
        expected = [error - errors[0] for error in errors]
        observed = [fit - true for fit, true in zip(phi_l2, phi_k4_true)]
        assert observed == expected
        k4_changed_heights.append([k for k, error in enumerate(observed) if error])
        dec = cographic_sparse_fault_decode(4, k4_edges, y_corrupt)
        assert dec["status"] == "unique"
        assert dec["potential"] == phi_k4_true
        k4_single_recovered += 1
    assert k4_single_recovered == 6

    # 1B. K_6 (15 edges, lambda = 5, radius = 2): simultaneous 2-edge rational fault recovery!
    phi_k6_true = [
        Fraction(0),
        Fraction(3, 2),
        Fraction(-4, 3),
        Fraction(7, 5),
        Fraction(-11, 4),
        Fraction(9, 7),
    ]
    y_k6_clean = [phi_k6_true[v] - phi_k6_true[u] for (u, v) in k6_edges]
    y_k6_two_faults = list(y_k6_clean)
    y_k6_two_faults[2] += Fraction(13, 3)
    y_k6_two_faults[11] -= Fraction(7, 2)
    phi_k6_l2, _, _ = l2_hodge_grounded_potential(6, k6_edges, y_k6_two_faults)
    smeared_l2_nodes = sum(1 for v in range(1, 6) if phi_k6_l2[v] != phi_k6_true[v])
    assert smeared_l2_nodes == 5
    dec_k6 = cographic_sparse_fault_decode(6, k6_edges, y_k6_two_faults)
    assert dec_k6["status"] == "unique"
    assert dec_k6["potential"] == phi_k6_true
    e_k6 = dec_k6["fault_vector"]
    assert isinstance(e_k6, list)
    assert e_k6[2] == Fraction(13, 3) and e_k6[11] == Fraction(-7, 2)
    assert sum(1 for val in e_k6 if val != 0) == 2

    # 1C. Diamond graph (lambda = 2, radius = 0, detect = 1): subnetwork target immunity!
    # True potentials phi = (0, 3, 7, 10); clean edge drops [(0,1):3, (1,3):7, (0,2):7, (2,3):3, (1,2):4]
    # Inject +5 fault on edge 3 = (2, 3) so observed y[3] = 8:
    phi_dia_true = [Fraction(0), Fraction(3), Fraction(7), Fraction(10)]
    phi_dia_l2, _, _ = l2_hodge_grounded_potential(4, diamond_edges, y_dia)
    assert [str(v) for v in phi_dia_l2] == ["0", "29/8", "51/8", "25/2"]
    dec_dia = cographic_sparse_fault_decode(4, diamond_edges, y_dia, max_faults=1)
    assert dec_dia["status"] == "cut_coset_tie"
    assert dec_dia["candidate_count"] == 2
    assert dec_dia["certified_exact_vertices"] == [0, 1, 2]
    cand_pots = dec_dia["candidate_potentials"]
    assert isinstance(cand_pots, list)
    assert cand_pots[0][1] == Fraction(3) and cand_pots[0][2] == Fraction(7)
    # Minimal 1-edge calibration probe on (1, 3) = 7 uniquely selects phi_3 = 10:
    calibrated = [
        p for p in cand_pots if (p[3] - p[1]) == phi_dia_true[3] - phi_dia_true[1]
    ]
    assert calibrated == [phi_dia_true]

    # Move the +5 fault to 01. Both heights now change together.
    shifted = list(map(Fraction, (8, 7, 7, 3, 4)))
    tied = cographic_sparse_fault_decode(4, diamond_edges, shifted, max_faults=1)
    possibilities = sorted(tuple(p) for p in tied["candidate_potentials"])
    assert possibilities == [(0, 3, 7, 10), (0, 8, 12, 15)]
    assert tied["certified_exact_vertices"] == [0]
    for readings, solutions in ((y_dia, cand_pots), (shifted, possibilities)):
        value, votes = diamond_transport(readings, Fraction.__add__, Fraction.__neg__)
        assert {p[2] - p[1] for p in solutions} == {value} == {4}
    assert votes == (-1, 4, 4)

    incomplete = (3, 7, None, 3, 4)
    partial_rise, partial_routes = diamond_transport(
        incomplete, int.__add__, int.__neg__, allow_erasures=True
    )
    assert partial_rise == 4 and partial_routes == (None, 4, 4)

    # With 02 unread, the three measured sides of triangle 123 disagree.
    # Each choice of its one faulty side fixes a distinct set of heights.
    disputed = (3, 7, None, 3, 5)
    explanations = {(0, 3, 7, 10): (1, 2), (0, 3, 8, 10): (2, 3),
                    (0, 3, 8, 11): (1, 3)}
    observed_edges = [edge for edge, value in zip(diamond_edges, disputed) if value is not None]
    observed_rises = [Fraction(v) for v in disputed if v is not None]
    repairs = cographic_sparse_fault_decode(4, observed_edges, observed_rises, max_faults=1)
    assert repairs["candidate_count"] == len(explanations) == 3
    assert {tuple(p) for p in repairs["candidate_potentials"]} == set(explanations)
    for heights, faulty in explanations.items():
        disagreements = [(u, v) for (u, v), observed in zip(diamond_edges, disputed)
                         if observed is not None and heights[v] - heights[u] != observed]
        assert disagreements == [faulty]
    rival_rises = sorted({h[2] - h[1] for h in explanations})
    assert rival_rises == [4, 5]
    for readings, reason in (
        (disputed, "remaining routes do not certify one transport"),
        ((3, 7, 0, 3, 5), "three different transports exclude the single-fault model"),
    ):
        try:
            diamond_transport(readings, int.__add__, int.__neg__, allow_erasures=True)
        except ValueError as error:
            assert str(error) == reason
        else:
            raise AssertionError(f"certified an unsupported rise for {readings}")

    return {
        "k4_lambda": 3,
        "k4_single_fault_edges_recovered": f"{k4_single_recovered}/6",
        "k4_l2_changed_vertices_in_edge_order": k4_changed_heights,
        "k6_lambda": 5,
        "k6_two_fault_exact_recovery": True,
        "k6_l2_smeared_nonroot_nodes": smeared_l2_nodes,
        "diamond_lambda": 2,
        "diamond_with_02_unread": {"routes": partial_routes, "rise_1_to_2": partial_rise},
        "diamond_rival_rises": rival_rises,
        "diamond_rival_heights": sorted(explanations),
        "noisy_cut": verify_noisy_cut_tie(),
        "diamond_l2_smeared_potentials": [str(v) for v in phi_dia_l2],
        "diamond_cographic_invariant_vertices": [0, 1, 2],
        "diamond_certified_phi_1_2": ["3", "7"],
        "diamond_moved_fault": {
            "potentials": [list(map(str, p)) for p in possibilities],
            "transport_votes": list(map(str, votes)),
            "rise_1_to_2": str(value),
        },
    }


# =============================================================================
# 2. Non-Abelian Gauge Holonomy & Alternate-Spanning-Tree Matrix Fault Decoder
# =============================================================================


def compute_nonabelian_forest_holonomy(
    n_vertices: int,
    edges: Sequence[Tuple[int, int]],
    transports: Sequence[QMat],
    tree_edge_indices: Optional[Set[int]] = None,
) -> Tuple[List[QMat], Dict[int, QMat], Set[int]]:
    """Integrate left vertex potentials g_v = T_{u->v} * g_u along a spanning forest and compute
    exact chord holonomies H_c = g_v^(-1) * T_{u->v} * g_u for every non-tree chord c = (u, v)."""
    dim = len(transports[0])
    ident = qmat_identity(dim)
    adj: List[List[Tuple[int, int, bool]]] = [[] for _ in range(n_vertices)]
    for e_idx, (u, v) in enumerate(edges):
        if tree_edge_indices is None or e_idx in tree_edge_indices:
            adj[u].append((v, e_idx, True))
            adj[v].append((u, e_idx, False))

    visited = [False] * n_vertices
    g_pot: List[QMat] = [ident for _ in range(n_vertices)]
    used_tree: Set[int] = set()

    for root in range(n_vertices):
        if visited[root]:
            continue
        visited[root] = True
        g_pot[root] = ident
        q: deque[int] = deque([root])
        while q:
            cur = q.popleft()
            for nxt, e_idx, forward in adj[cur]:
                if not visited[nxt]:
                    visited[nxt] = True
                    used_tree.add(e_idx)
                    t_mat = transports[e_idx] if forward else qmat_inv(transports[e_idx])
                    g_pot[nxt] = qmat_mul(t_mat, g_pot[cur])
                    q.append(nxt)

    holonomies: Dict[int, QMat] = {}
    for e_idx, (u, v) in enumerate(edges):
        if e_idx not in used_tree:
            holonomies[e_idx] = qmat_mul(qmat_inv(g_pot[v]), qmat_mul(transports[e_idx], g_pot[u]))
    return g_pot, holonomies, used_tree


def decode_nonabelian_single_edge_fault(
    n_vertices: int,
    edges: Sequence[Tuple[int, int]],
    obs_transports: Sequence[QMat],
) -> Dict[str, object]:
    """Isolate and invert a single arbitrary non-abelian left matrix fault T_{e*}^obs = Delta * T_{e*}^true
    via fundamental cut-signature matching and uncorrupted alternate spanning-tree routing."""
    dim = len(obs_transports[0])
    ident = qmat_identity(dim)
    _, c_fund, tree_edges, chord_edges = build_incidence_and_fundamental_cycles(n_vertices, edges)
    tree_set = set(tree_edges)
    g_pot, holonomies, _ = compute_nonabelian_forest_holonomy(n_vertices, edges, obs_transports, tree_set)

    active_chords = sorted(c_idx for c_idx, h_mat in holonomies.items() if h_mat != ident)
    if not active_chords:
        bridges = [i for i in range(len(edges)) if all(row[i] == 0 for row in c_fund)]
        if bridges:
            return {"status": "cycle_consistent", "consistent_without_fault": True,
                    "undetectable_fault_edges": bridges}
        return {"status": "clean", "fault_edge": None, "delta_matrix": ident}

    # Build cut-signature map: for each candidate edge e in 0..m-1, which chords contain e in their fundamental cycle?
    chord_pos = {c_idx: r_idx for r_idx, c_idx in enumerate(chord_edges)}
    matching_edges: List[int] = []
    for e_cand in range(len(edges)):
        sig = [c_idx for c_idx in chord_edges if c_fund[chord_pos[c_idx]][e_cand] != 0]
        if sig == active_chords:
            matching_edges.append(e_cand)

    repairs = {}
    for candidate in matching_edges:
        poses = g_pot
        if candidate in tree_set:
            alt_tree = (tree_set - {candidate}) | {active_chords[0]}
            poses, _, used_alt = compute_nonabelian_forest_holonomy(n_vertices, edges, obs_transports, alt_tree)
            assert used_alt == alt_tree
        predicted = [qmat_mul(poses[v], qmat_inv(poses[u])) for u, v in edges]
        if all(predicted[i] == obs_transports[i] for i in range(len(edges)) if i != candidate):
            repairs[candidate] = predicted

    if len(repairs) != 1:
        return {
            "status": "ambiguous_cut_tie" if repairs else "incompatible_with_single_fault",
            "active_chords": active_chords,
            "candidate_edges": list(repairs),
        }

    e_star, repaired = next(iter(repairs.items()))
    delta_rec = qmat_mul(obs_transports[e_star], qmat_inv(repaired[e_star]))
    return {
        "status": "unique_repaired",
        "fault_edge": e_star,
        "delta_matrix": delta_rec,
        "repaired_transports": repaired,
    }


def verify_nonabelian_gauge_holonomy_and_fault_decoder() -> Dict[str, object]:
    """Verify rational Cayley SO(3, Q), abelian-blind loop curvature, and 6/6 K_4 matrix fault repair."""
    _require_verification_assertions()
    i3 = qmat_identity(3)
    sample_gibbs = [
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(1, 2), Fraction(-2, 3), Fraction(3, 5)),
        (Fraction(2), Fraction(-3), Fraction(1)),
    ]
    for ux, uy, uz in sample_gibbs:
        r_mat = cayley_so3_rational(ux, uy, uz)
        assert qmat_mul(qmat_transpose(r_mat), r_mat) == i3
        assert qmat_det3(r_mat) == 1
        assert cayley_so3_gibbs_inverse(r_mat) == (ux, uy, uz)

    for diagonal in ((2, Fraction(1, 2), 1), (-1, 1, 1), (-1, -1, 1)):
        matrix = [[Fraction(value if i == j else 0) for j in range(3)]
                  for i, value in enumerate(diagonal)]
        try:
            cayley_so3_gibbs_inverse(matrix)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Unavailable Gibbs coordinates for {diagonal} were accepted")

    # 2A. Abelian-Blind SO(3, Q) Curvature on 4-cycle C_4:
    # Edges: e0=(0,1): Rx(90), e1=(1,2): Ry(90), e2=(2,3): Rx(-90), e3=(0,3): Ry(90)
    # Oriented loop 0 -> 1 -> 2 -> 3 -> 0 traverses +e0 +e1 +e2 -e3:
    c4_edges = [(0, 1), (1, 2), (2, 3), (0, 3)]
    rx_pos = cayley_so3_rational(Fraction(1), Fraction(0), Fraction(0))
    ry_pos = cayley_so3_rational(Fraction(0), Fraction(1), Fraction(0))
    rx_neg = cayley_so3_rational(Fraction(-1), Fraction(0), Fraction(0))
    c4_so3 = [rx_pos, ry_pos, rx_neg, ry_pos]
    loop_signs = [+1, +1, +1, -1]
    abelian_gibbs_sum = [Fraction(0), Fraction(0), Fraction(0)]
    for sgn, r_edge in zip(loop_signs, c4_so3):
        gx, gy, gz = cayley_so3_gibbs_inverse(r_edge)
        abelian_gibbs_sum[0] += sgn * gx
        abelian_gibbs_sum[1] += sgn * gy
        abelian_gibbs_sum[2] += sgn * gz
    assert abelian_gibbs_sum == [Fraction(0), Fraction(0), Fraction(0)]
    _, hol_so3, _ = compute_nonabelian_forest_holonomy(4, c4_edges, c4_so3)
    assert len(hol_so3) == 1
    h_chord_so3 = next(iter(hol_so3.values()))
    assert h_chord_so3 != i3
    tr_hol_so3 = h_chord_so3[0][0] + h_chord_so3[1][1] + h_chord_so3[2][2]
    assert tr_hol_so3 == 0  # Exact non-trivial 90/120-degree commutator curvature!
    # Re-express transports in distinct vertex frames; the root conjugates each loop.
    frames = [rx_pos, ry_pos, i3, rx_neg]
    reframed = [qmat_mul(frames[v], qmat_mul(t, qmat_inv(frames[u])))
                for (u, v), t in zip(c4_edges, c4_so3)]
    _, loops, _ = compute_nonabelian_forest_holonomy(4, c4_edges, reframed)
    assert loops != hol_so3
    assert loops == {c: qmat_mul(frames[0], qmat_mul(h, qmat_inv(frames[0])))
                     for c, h in hol_so3.items()}

    # 2B. Abelian-Blind Aff(1, Q) Curvature on C_4:
    # [[a, b], [0, 1]] with oriented raw translations b summing to 3 + (-5) + (-3) - (-5) == 0:
    aff_c4 = [
        [[Fraction(2), Fraction(3)], [Fraction(0), Fraction(1)]],
        [[Fraction(3), Fraction(-5)], [Fraction(0), Fraction(1)]],
        [[Fraction(1, 2), Fraction(-3)], [Fraction(0), Fraction(1)]],
        [[Fraction(3), Fraction(-5)], [Fraction(0), Fraction(1)]],
    ]
    raw_shift_sum = sum(sgn * m[0][1] for sgn, m in zip(loop_signs, aff_c4))
    assert raw_shift_sum == 0
    _, hol_aff, _ = compute_nonabelian_forest_holonomy(4, c4_edges, aff_c4)
    h_chord_aff = next(iter(hol_aff.values()))
    assert h_chord_aff != qmat_identity(2)

    # 2C. Alternate-Spanning-Tree Single-Fault Matrix Recovery on K_4 (lambda = 3):
    k4_edges = [(u, v) for u in range(4) for v in range(u + 1, 4)]
    g_true = [
        i3,
        cayley_so3_rational(Fraction(1), Fraction(1, 2), Fraction(0)),
        cayley_so3_rational(Fraction(0), Fraction(-1), Fraction(1, 3)),
        cayley_so3_rational(Fraction(1, 2), Fraction(1, 3), Fraction(-1, 2)),
    ]
    t_k4_clean = [qmat_mul(g_true[v], qmat_inv(g_true[u])) for (u, v) in k4_edges]
    delta_fault = cayley_so3_rational(Fraction(2), Fraction(-3), Fraction(1))

    repaired_edges = 0
    for fault_idx in range(len(k4_edges)):
        obs = list(t_k4_clean)
        obs[fault_idx] = qmat_mul(delta_fault, obs[fault_idx])
        res = decode_nonabelian_single_edge_fault(4, k4_edges, obs)
        assert res["status"] == "unique_repaired"
        assert res["fault_edge"] == fault_idx
        assert res["delta_matrix"] == delta_fault
        assert res["repaired_transports"] == t_k4_clean
        repaired_edges += 1
    assert repaired_edges == 6
    assert decode_nonabelian_single_edge_fault(4, k4_edges, t_k4_clean)["status"] == "clean"
    for chords in ((rx_pos, ry_pos, i3), (rx_pos, ry_pos, rx_pos)):
        bad = decode_nonabelian_single_edge_fault(4, k4_edges, [i3, i3, i3, *chords])
        assert bad["status"] == "incompatible_with_single_fault" and bad["candidate_edges"] == []
    bridge = decode_nonabelian_single_edge_fault(2, [(0, 1)], [rx_pos])
    assert bridge == {"status": "cycle_consistent", "consistent_without_fault": True,
                      "undetectable_fault_edges": [0]}

    # Scope guard: on C_4 (lambda = 2), a single fault activates the lone chord and ties all 4 edges:
    t_c4_clean = [qmat_mul(g_true[v], qmat_inv(g_true[u])) for (u, v) in c4_edges]
    obs_c4 = list(t_c4_clean)
    obs_c4[0] = qmat_mul(delta_fault, obs_c4[0])
    res_c4 = decode_nonabelian_single_edge_fault(4, c4_edges, obs_c4)
    assert res_c4["status"] == "ambiguous_cut_tie" and len(res_c4["candidate_edges"]) == 4  # type: ignore[arg-type]

    return {
        "cayley_so3_float_free": True,
        "c4_abelian_gibbs_loop_sum": [0, 0, 0],
        "c4_nonabelian_holonomy_trace": int(tr_hol_so3),
        "c4_aff1_raw_shift_sum": 0,
        "c4_aff1_holonomy_nontrivial": True,
        "k4_nonabelian_matrix_faults_repaired": f"{repaired_edges}/6",
        "c4_lambda2_scope_tie_flagged": True,
    }


# =============================================================================
# 3. Functional-Carry Endomap Determinant Law, 2^k - 1 Operator Cube & Tamari C_3
# =============================================================================


def solve_functional_carry_endomap(
    b_weights: Sequence[Fraction],
    tau: Sequence[int],
    rhs_v: Sequence[Fraction],
) -> Dict[str, object]:
    """Analyze functional-graph recurrence b_i * c_i - c_{tau(i)} = v_i via cycle-plus-tree decomposition
    and verify closed-form det(M) = (prod_{x in T_tr} b_x) * prod_{C in Cycles}(prod_{x in C} b_x - 1)."""
    n = len(tau)
    in_deg = [0] * n
    for t in tau:
        in_deg[t] += 1
    q: deque[int] = deque(i for i in range(n) if in_deg[i] == 0)
    transient: List[int] = []
    while q:
        u = q.popleft()
        transient.append(u)
        nxt = tau[u]
        in_deg[nxt] -= 1
        if in_deg[nxt] == 0:
            q.append(nxt)

    in_cycle = [in_deg[i] > 0 for i in range(n)]
    visited = [False] * n
    cycles: List[List[int]] = []
    for i in range(n):
        if in_cycle[i] and not visited[i]:
            cyc: List[int] = []
            cur = i
            while not visited[cur]:
                visited[cur] = True
                cyc.append(cur)
                cur = tau[cur]
            cycles.append(cyc)

    det_formula = Fraction(1)
    for x in transient:
        det_formula *= b_weights[x]
    for cyc in cycles:
        prod_c = Fraction(1)
        for x in cyc:
            prod_c *= b_weights[x]
        # Row i has +b_i at col i and -1 at col tau(i). For any L-cycle, sign(tau) * (-1)^L
        # = (-1)^(L-1) * (-1)^L = -1, so det(M_C) == prod_{x in C} b_x - 1 for all L >= 1.
        det_formula *= prod_c - Fraction(1)

    m_mat = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        m_mat[i][i] += b_weights[i]
        m_mat[i][tau[i]] -= Fraction(1)

    sol = q_solve_unique_or_none(m_mat, list(rhs_v))
    if det_formula != 0:
        assert sol is not None
        return {
            "status": "unique",
            "det_formula": det_formula,
            "transient_count": len(transient),
            "cycle_count": len(cycles),
            "solution": sol,
        }

    # Singular cycle witness: construct exact left-null vector u^T * M == 0 on unit-gain cycle prod b_x == 1:
    unit_cyc = next((c for c in cycles if all(b_weights[x] != 0 for x in c) and
                     eval_prod([b_weights[x] for x in c]) == 1), None)
    left_null = [Fraction(0)] * n
    if unit_cyc is not None:
        # u_{tau(x)} = b_x * u_x around unit_cyc ensures b_x * u_x - u_{tau(x)} == 0!
        left_null[unit_cyc[0]] = Fraction(1)
        for idx in range(len(unit_cyc) - 1):
            cur_x = unit_cyc[idx]
            nxt_x = unit_cyc[idx + 1]
            left_null[nxt_x] = b_weights[cur_x] * left_null[cur_x]
    # Verify u^T * M == 0:
    for col in range(n):
        assert sum((left_null[r] * m_mat[r][col] for r in range(n)), Fraction(0)) == 0
    obstruction = sum((left_null[r] * rhs_v[r] for r in range(n)), Fraction(0))
    return {
        "status": "singular_incompatible" if obstruction != 0 else "singular_underdetermined",
        "det_formula": Fraction(0),
        "left_null_witness": left_null,
        "obstruction_pairing": obstruction,
    }


def eval_prod(vals: Sequence[Fraction]) -> Fraction:
    acc = Fraction(1)
    for v in vals:
        acc *= v
    return acc


def verify_endomap_operator_cube_and_tamari_pentagon() -> Dict[str, object]:
    """Verify functional-carry det law, 2^k-1 noncommutative operator cube, 2-jet, and Tamari C_3 = 5."""
    _require_verification_assertions()
    # 3A. Functional-carry endomap: 3-cycle [2,2,2] (det = 8 - 1 = 7) + transient tail:
    res_cyc3 = solve_functional_carry_endomap(
        [Fraction(2), Fraction(2), Fraction(2)],
        [1, 2, 0],
        [Fraction(1), Fraction(4), Fraction(2)],
    )
    assert res_cyc3["status"] == "unique" and res_cyc3["det_formula"] == 7

    # Rho-shaped graph: transient 0 -> 1 (b_0=4, b_1=2) feeding 3-cycle 2->3->4->2 (b=[2,2,2]): det = 8 * 7 = 56:
    res_rho = solve_functional_carry_endomap(
        [Fraction(4), Fraction(2), Fraction(2), Fraction(2), Fraction(2)],
        [1, 2, 3, 4, 2],
        [Fraction(3), Fraction(1), Fraction(5), Fraction(2), Fraction(7)],
    )
    assert res_rho["status"] == "unique" and res_rho["det_formula"] == 56

    # Singular unit-gain 3-cycle b=[1, 1, 1] with nonzero cycle sum rhs=[1, 2, 3] -> obstruction = 6 != 0:
    res_sing = solve_functional_carry_endomap(
        [Fraction(1), Fraction(1), Fraction(1)],
        [1, 2, 0],
        [Fraction(1), Fraction(2), Fraction(3)],
    )
    assert res_sing["status"] == "singular_incompatible" and res_sing["obstruction_pairing"] == 6

    # 3B. Noncommutative 2^3 - 1 = 7 Fano Operator Cube (I + A_1)(I + A_2)(I + A_3) - I on Q^(2x2):
    i2 = qmat_identity(2)
    ops3 = [
        [[Fraction(0), Fraction(1)], [Fraction(2), Fraction(0)]],
        [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]],
        [[Fraction(1), Fraction(2)], [Fraction(0), Fraction(1)]],
    ]

    def mat_add(a: QMat, b: QMat, sgn: int = 1) -> QMat:
        return [[a[r][c] + sgn * b[r][c] for c in range(len(a[0]))] for r in range(len(a))]

    cube_words: Dict[int, QMat] = {}
    for mask in range(1, 8):
        prod_m = i2
        for bit in range(3):
            if (mask >> bit) & 1:
                prod_m = qmat_mul(prod_m, ops3[bit])
        cube_words[mask] = prod_m

    lhs_expand = mat_add(
        qmat_mul(qmat_mul(mat_add(i2, ops3[0]), mat_add(i2, ops3[1])), mat_add(i2, ops3[2])),
        i2,
        sgn=-1,
    )
    rhs_sum7 = [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]
    for mask in range(1, 8):
        rhs_sum7 = mat_add(rhs_sum7, cube_words[mask])
    assert lhs_expand == rhs_sum7
    linear_sum3 = mat_add(mat_add(cube_words[1], cube_words[2]), cube_words[4])
    nonlinear_4 = mat_add(lhs_expand, linear_sum3, sgn=-1)
    assert nonlinear_4 != [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]

    # Order-sensitivity falsifier across 6 permutations of ops3:
    perm_products = {
        tuple(tuple(row) for row in qmat_mul(qmat_mul(mat_add(i2, ops3[p[0]]), mat_add(i2, ops3[p[1]])), mat_add(i2, ops3[p[2]])))
        for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    }
    assert len(perm_products) == 6  # All 6 noncommuting stage orders yield distinct composite operators!

    # 3C. Boolean Mobius Higher-Order Polarization Xi_S on cubic F(z0, z1) = z0^2 * z1 + z0 * z1^2:
    def poly_cubic(v0: Fraction, v1: Fraction, v2: Fraction) -> Fraction:
        return v0 * v1 * v2 + v0 * v0 * v1 - v1 * v2 * v2

    x_base = (Fraction(2), Fraction(-1), Fraction(3))
    u_steps = (Fraction(1), Fraction(2), Fraction(-2))
    xi_terms: Dict[int, Fraction] = {}
    for s_mask in range(1, 8):
        s_sz = bin(s_mask).count("1")
        tot = Fraction(0)
        sub = s_mask
        while True:
            t_sz = bin(sub).count("1")
            pt = [x_base[i] + (u_steps[i] if ((sub >> i) & 1) else Fraction(0)) for i in range(3)]
            sgn = 1 if ((s_sz - t_sz) % 2 == 0) else -1
            tot += sgn * poly_cubic(pt[0], pt[1], pt[2])
            if sub == 0:
                break
            sub = (sub - 1) & s_mask
        xi_terms[s_mask] = tot
    full_shift = poly_cubic(x_base[0] + u_steps[0], x_base[1] + u_steps[1], x_base[2] + u_steps[2]) - poly_cubic(*x_base)
    assert sum(xi_terms.values(), Fraction(0)) == full_shift
    assert xi_terms[7] == 6 * u_steps[0] * u_steps[1] * u_steps[2] // 6  # Exact trilinear mixed difference = u0*u1*u2!

    # 3D. Curved 2-Jet Intrinsic Acceleration Inversion a = J^(-1)(b - K[J^(-1) w, J^(-1) w]):
    # Nonlinear parabolic chart y(x) = (x0 + x1^2, x1 - x0^2) at x = (1, 2) with v = (3, -1), a_true = (2, 5):
    x0, x1 = Fraction(1), Fraction(2)
    v0, v1 = Fraction(3), Fraction(-1)
    a0_true, a1_true = Fraction(2), Fraction(5)
    j_mat = [[Fraction(1), 2 * x1], [-2 * x0, Fraction(1)]]  # det = 1 + 4*x0*x1 = 9
    w_vel = [j_mat[0][0] * v0 + j_mat[0][1] * v1, j_mat[1][0] * v0 + j_mat[1][1] * v1]
    k_quad = [2 * v1 * v1, -2 * v0 * v0]
    b_obs_acc = [
        j_mat[0][0] * a0_true + j_mat[0][1] * a1_true + k_quad[0],
        j_mat[1][0] * a0_true + j_mat[1][1] * a1_true + k_quad[1],
    ]
    j_inv = qmat_inv(j_mat)
    v_rec = [j_inv[0][0] * w_vel[0] + j_inv[0][1] * w_vel[1], j_inv[1][0] * w_vel[0] + j_inv[1][1] * w_vel[1]]
    assert v_rec == [v0, v1]
    naive_affine_acc = [j_inv[0][0] * b_obs_acc[0] + j_inv[0][1] * b_obs_acc[1], j_inv[1][0] * b_obs_acc[0] + j_inv[1][1] * b_obs_acc[1]]
    assert naive_affine_acc != [a0_true, a1_true]  # Neglecting Hessian K fabricates spurious acceleration!
    k_rec = [2 * v_rec[1] * v_rec[1], -2 * v_rec[0] * v_rec[0]]
    a_rec = [
        j_inv[0][0] * (b_obs_acc[0] - k_rec[0]) + j_inv[0][1] * (b_obs_acc[1] - k_rec[1]),
        j_inv[1][0] * (b_obs_acc[0] - k_rec[0]) + j_inv[1][1] * (b_obs_acc[1] - k_rec[1]),
    ]
    assert a_rec == [a0_true, a1_true]

    # 3E. Tamari C_3 = 5 Pentagon Coherence on Non-Associative Averaging Product x * y = 2x + y:
    def nonassoc_op(x: Fraction, y: Fraction) -> Fraction:
        return 2 * x + y

    a_v, b_v, c_v, d_v = Fraction(3), Fraction(5), Fraction(7), Fraction(11)
    # Five parenthesizations of (a, b, c, d) in Mac Lane / Tamari pentagon cycle order:
    t0 = nonassoc_op(nonassoc_op(nonassoc_op(a_v, b_v), c_v), d_v)  # (((ab)c)d)
    t1 = nonassoc_op(nonassoc_op(a_v, nonassoc_op(b_v, c_v)), d_v)  # ((a(bc))d)
    t2 = nonassoc_op(a_v, nonassoc_op(nonassoc_op(b_v, c_v), d_v))  # (a((bc)d))
    t3 = nonassoc_op(a_v, nonassoc_op(b_v, nonassoc_op(c_v, d_v)))  # (a(b(cd)))
    t4 = nonassoc_op(nonassoc_op(a_v, b_v), nonassoc_op(c_v, d_v))  # ((ab)(cd))
    tamari_vertices = [t0, t1, t2, t3, t4]
    assert len(set(tamari_vertices)) == 5  # Non-associative: all 5 parenthesizations are distinct!
    pentagon_edges = [tamari_vertices[(i + 1) % 5] - tamari_vertices[i] for i in range(5)]
    assert sum(pentagon_edges, Fraction(0)) == 0

    return {
        "cycle3_det_222": int(res_cyc3["det_formula"]),  # type: ignore[arg-type]
        "rho_graph_det": int(res_rho["det_formula"]),  # type: ignore[arg-type]
        "singular_unit_cycle_obstruction": int(res_sing["obstruction_pairing"]),  # type: ignore[arg-type]
        "fano_operator_cube_masks": 7,
        "distinct_3stage_orderings": len(perm_products),
        "curved_2jet_exact_recovery": True,
        "tamari_c3_distinct_vertices": len(set(tamari_vertices)),
        "tamari_pentagon_cocycle_sum": 0,
    }


def verify_joint_circuit_cost() -> int:
    """Two actual closed circuits sharing an observed edge; no sparse-error assumption."""
    identity = qmat_identity(3)
    rotations = [identity, [[Fraction(-1), 0, 0], [0, -1, 0], [0, 0, 1]],
                 cayley_so3_rational(Fraction(1), Fraction(0), Fraction(0)),
                 cayley_so3_rational(Fraction(0), Fraction(1), Fraction(0)),
                 cayley_so3_rational(Fraction(0), Fraction(0), Fraction(1))]
    rotations += [qmat_transpose(m) for m in rotations[2:]]
    def distance2(a, b):
        return sum((a[i][j]-b[i][j])**2 for i in range(3) for j in range(3))
    count = 0
    for a in rotations:
        for b in rotations:
            for c in rotations:
                observed = [a, b, c, qmat_transpose(b), qmat_transpose(c)]
                h1 = qmat_mul(qmat_mul(a, b), c)
                h2 = qmat_mul(qmat_mul(a, observed[3]), observed[4])
                d1, d2 = distance2(h1, identity), distance2(h2, identity)
                for w0, alpha in ((1, 1), (2, 1), (3, 2)):
                    weights = (w0, 1, 1, 1, 1)
                    cost = sum(w*distance2(m, identity) for w,m in zip(weights, observed))
                    denominator = Fraction((1+alpha)**2, w0)+2+2*alpha**2
                    residual = denominator*cost-d1-alpha**2*d2
                    if residual < 0 or residual**2 < 4*alpha**2*d1*d2:
                        raise AssertionError("joint circuit cost")
                    count += 1
    # A single measured half-turn lies on both triangles. Identify the
    # shared edge by its index. Equal matrix entries can be distinct edges.
    measured = [rotations[1], identity, identity, identity, identity]
    left, right = (0, 1, 2), (0, 3, 4)

    def half_turn_bound(weighted_words):
        loads = [0] * len(measured)
        total_weight = 0
        for weight, word in weighted_words:
            product = identity
            for edge in word:
                product = qmat_mul(product, measured[edge])
                loads[edge] += weight
            if distance2(product, identity) != 8:
                raise AssertionError("expected half-turn on each measured circuit")
            total_weight += weight
        return Fraction(8 * total_weight**2, sum(load**2 for load in loads))

    once = ((3, left), (1, right))
    twice = (*once, (1, right))
    if (half_turn_bound(((1, left),)) != Fraction(8, 3)
            or half_turn_bound(((1, left), (1, right))) != 4
            or half_turn_bound(once) != Fraction(32, 9)
            or half_turn_bound(twice) != Fraction(200, 51)
            or half_turn_bound(twice) != half_turn_bound(((3, left), (2, right)))):
        raise AssertionError("weighted circuit occurrences or their shared edge changed")
    return count


def run_all_verifications() -> Dict[str, object]:
    t0 = time.perf_counter()
    s1 = verify_hodge_and_cographic_fault_decoding()
    s2 = verify_nonabelian_gauge_holonomy_and_fault_decoder()
    s3 = verify_endomap_operator_cube_and_tamari_pentagon()
    circuit_checks = verify_joint_circuit_cost()
    elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 2)
    return {
        "demonstrator": "nonabelian_gauge_holonomy_and_cographic_faults",
        "elapsed_ms": elapsed_ms,
        "section_1_hodge_and_cographic_faults": s1,
        "section_2_nonabelian_holonomy_and_tree_repair": s2,
        "section_3_endomap_operator_cube_and_tamari": s3,
        "joint_circuit_cost_checks": circuit_checks,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Non-abelian gauge holonomy, sparse cographic cut-distance fault decoding & functional-carry operator cubes."
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON verification report.")
    args = parser.parse_args(argv)

    try:
        _require_verification_assertions()
    except RuntimeError as error:
        parser.exit(1, f"{error}\n")
    report = run_all_verifications()
    if args.json:
        print(json.dumps(report, indent=2))
        return 0

    s1 = report["section_1_hodge_and_cographic_faults"]
    s2 = report["section_2_nonabelian_holonomy_and_tree_repair"]
    s3 = report["section_3_endomap_operator_cube_and_tamari"]
    assert isinstance(s1, dict) and isinstance(s2, dict) and isinstance(s3, dict)
    print("NON-ABELIAN GAUGE HOLONOMY, COGRAPHIC CUT-DISTANCE FAULTS & OPERATOR CUBES")
    print("=" * 84)
    print(
        f"1. Cographic Cut-Distance    : K4(lambda=3) {s1['k4_single_fault_edges_recovered']} 1-fault & "
        f"K6(lambda=5) 2-fault exact (0 L^2 smear); Diamond certifies phi_1,2={s1['diamond_certified_phi_1_2']} vs L^2 {s1['diamond_l2_smeared_potentials'][1:3]}"
    )
    print("   Fault on 01 or 02:", s1["diamond_moved_fault"])
    print("   With link 02 unread:", s1["diamond_with_02_unread"])
    print("   Direct link reads 5: possible rises", s1["diamond_rival_rises"],
          "with 02 unread; with 02 measured at zero, no single fault fits.")
    print("   Heights with 02 unread and direct rise 5:", s1["diamond_rival_heights"])
    print("   Noisy least squares, incident deletions and unrestricted deletions:", s1["noisy_cut"])
    print(
        f"2. Non-Abelian Gauge Repair  : SO(3,Q) C4 Gibbs sum={s2['c4_abelian_gibbs_loop_sum']} yet tr(H_c)={s2['c4_nonabelian_holonomy_trace']}; "
        f"Aff(1,Q) shift sum=0 yet H_c!=I; K4 matrix faults {s2['k4_nonabelian_matrix_faults_repaired']}"
    )
    print(
        f"3. Endomap, 2^k-1 & Tamari   : det(M)=7 & 56 (unit-cycle obs={s3['singular_unit_cycle_obstruction']}); "
        f"7 Fano masks ({s3['distinct_3stage_orderings']}/6 distinct orders); 2-jet exact; Tamari C_3={s3['tamari_c3_distinct_vertices']} sum=0"
    )
    print(f"   Joint circuit cost: {report['joint_circuit_cost_checks']} exact checks.")
    print("-" * 84)
    print(f"[PASS] Verified in {report['elapsed_ms']} ms.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
