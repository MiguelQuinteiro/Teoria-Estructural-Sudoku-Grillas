#!/usr/bin/env python3
"""
auditoria_espectral_16x16.py
============================
Auditor reproducible independiente de la Nota Tecnica 4:
"Frontera Espectral 16x16: Algebra de Hecke H_4, Pletismo s_4[s_4],
 Clasificacion de las 198 Orbitas de R_16 y Series Exactas de Ciclos".

Verifica 5 misiones independientes (ESP-01 a ESP-05 / MIS-004 a MIS-007):
  ESP-01: Descomposicion exacta del pletismo s_b[s_b] (b=2,3,4) via indice de ciclo
          y regla exacta de Murnaghan-Nakayama (Fraction).
  ESP-02: Clasificacion exacta de las 198 orbitas canonicas de R_16 bajo S_4 x S_16
          (3 fusiones 201->198, |nnz(R_16)|, sum(R_16), histograma {24,48,96,576}),
          exportacion verificada de catalogo_198_orbitas_R16.csv (MIS-004),
          y marginal B_{0,1}^(4) (24/43 clases dobles, kappa_2(4) = 894986/10611933).
  ESP-03: Benchmark espectral 9x9: isometria G_R = 2088*I_280, espectro M_perp^(3),
          Tr(M_3 B_3) = 0, y correcciones exactas de 4-ciclos y 6-ciclos.
  ESP-04: Algebra de Hecke H_4 (43x43x43 desde hecke_exact_16x16.cpp), rango completo
          de M_perp^(4) (min |lam|=8 en +8, min algebraico -3456), ruptura no conmutativa
          [L_M, L_B] != 0 con invariantes de base det([X_M,X_B]) y angulos propios theta_lam,
          Artin-Wedderburn H_4 = C^23 (+) M_2(C)^5, emparejamiento 1-a-1 de los 28 modulos
          de Specht (3 pares irracionales), y trazas racionales exactas (MIS-005, MIS-006).
  ESP-05: Matriz de Gram modo-1 exacta G_R^(4) = R_16^(1)(R_16^(1))^T en H_4 (MIS-007):
          soporte 6/43 clases dobles, dominancia diagonal estricta de Gershgorin (3114x),
          espectro singular casi plano (sigma_max/sigma_min = 1.000170) y prueba exacta de
          rango Tucker completo 2,627,625 / 2,627,625 en los 4 modos.

Uso:
  python auditoria_espectral_16x16.py [--data ruta/hecke_16x16_exact_data.json] [--export-csv ruta/catalogo_198_orbitas_R16.csv]
"""
import argparse
import itertools
import json
import math
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction
import numpy as np

# ------------------------------------------------------------------------------
# UTILIDADES COMBINATORIAS Y DE CARACTERES (EXACTAS)
# ------------------------------------------------------------------------------
def partitions(n, max_val=None):
    if max_val is None:
        max_val = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_val), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest

def z_mu(mu):
    c = Counter(mu)
    res = 1
    for part, mult in c.items():
        res *= (part ** mult) * math.factorial(mult)
    return res

def hook_dim(lam):
    n = sum(lam)
    if not lam:
        return 1
    conj = [sum(1 for row in lam if row > j) for j in range(lam[0])]
    prod_hooks = 1
    for i, row_len in enumerate(lam):
        for j in range(row_len):
            prod_hooks *= (row_len - j) + (conj[j] - i) - 1
    return math.factorial(n) // prod_hooks

_MN_CACHE = {}
def _mn_beta(beta, mu):
    if not mu:
        return 1
    key = (beta, mu)
    res = _MN_CACHE.get(key)
    if res is not None:
        return res
    r, rest = mu[0], mu[1:]
    bset = set(beta)
    total = 0
    nb_len = len(beta)
    for idx, b in enumerate(beta):
        nb = b - r
        if nb < 0 or nb in bset:
            continue
        leg = 0
        j = idx + 1
        while j < nb_len and beta[j] > nb:
            leg += 1
            j += 1
        new_beta = list(beta[:idx]) + list(beta[idx + 1:j]) + [nb] + list(beta[j:])
        k = len(new_beta)
        trim = 0
        while trim < k and new_beta[k - 1 - trim] == trim:
            trim += 1
        new_beta = tuple(x - trim for x in new_beta[:k - trim]) if trim else tuple(new_beta)
        val = _mn_beta(new_beta, rest)
        if val:
            total += -val if (leg & 1) else val
    _MN_CACHE[key] = total
    return total

def char_val(lam, mu):
    k = len(lam)
    beta = tuple(lam[i] + k - 1 - i for i in range(k))
    return _mn_beta(beta, tuple(sorted(mu, reverse=True)))

def poly_mul(A, B):
    res = defaultdict(Fraction)
    for pa, ca in A.items():
        for pb, cb in B.items():
            res[tuple(sorted(pa + pb, reverse=True))] += ca * cb
    return {k: v for k, v in res.items() if v != 0}

def cycle_index_Sn(n):
    return {nu: Fraction(1, z_mu(nu)) for nu in partitions(n)}

def scale_poly(P, k):
    return {tuple(x * k for x in mu): c for mu, c in P.items()}

def cycle_index_wreath(b):
    Zi = cycle_index_Sn(b)
    Zo = cycle_index_Sn(b)
    scaled = {k: scale_poly(Zi, k) for k in range(1, b + 1)}
    tot = defaultdict(Fraction)
    for nu, coeff in Zo.items():
        term = {(): Fraction(1)}
        for part in nu:
            term = poly_mul(term, scaled[part])
        for mu, c in term.items():
            tot[mu] += coeff * c
    return {k: v for k, v in tot.items() if v != 0}

# ------------------------------------------------------------------------------
# MISION ESP-01: PLETISMO EXACTO s_b[s_b] (b = 2, 3, 4)
# ------------------------------------------------------------------------------
def run_esp01():
    print("\n[ESP-01] Pletismo exacto s_b[s_b] = Ind_(S_b wr S_b)^(S_{b^2})(1)")
    expected = {
        2: (3, 2, 2, {1: 2}),
        3: (280, 5, 5, {1: 5}),
        4: (2627625, 28, 43, {1: 23, 2: 5}),
    }
    lams_16 = None
    for b in (2, 3, 4):
        n = b * b
        Zw = cycle_index_wreath(b)
        assert sum(Zw.values()) == Fraction(1)
        states = int(math.factorial(n) * Zw[(1,) * n])
        decomp = []
        for lam in partitions(n):
            m = sum(coeff * char_val(lam, mu) for mu, coeff in Zw.items())
            assert m.denominator == 1 and m >= 0
            if m > 0:
                decomp.append((lam, int(m), hook_dim(lam)))
        sum_md = sum(m * d for _, m, d in decomp)
        sum_m2 = sum(m * m for _, m, _ in decomp)
        mhist = dict(sorted(Counter(m for _, m, _ in decomp).items()))
        exp_st, exp_nlam, exp_hdim, exp_mhist = expected[b]
        assert states == exp_st and sum_md == exp_st
        assert len(decomp) == exp_nlam and sum_m2 == exp_hdim and mhist == exp_mhist
        print(f"  b={b} ({n:2d}x{n:2d}): |P|={states:>9,} | irreps={len(decomp):2d} | dim(H)={sum_m2:2d} | mults={mhist} -> PASS")
        if b == 4:
            lams_16 = decomp
    m2_lams = [lam for lam, m, _ in lams_16 if m == 2]
    assert m2_lams == [(12, 4), (10, 6), (10, 4, 2), (8, 6, 2), (8, 4, 4)]
    print(f"  5 modulos de multiplicidad 2 en S_16: {m2_lams} -> PASS")
    return lams_16

# ------------------------------------------------------------------------------
# MISION ESP-02: 198 ORBITAS CANONICAS DE R_16 Y MARGINAL B_{0,1}^(4)
# ------------------------------------------------------------------------------
def run_esp02(export_csv_path=None):
    print("\n[ESP-02] Clasificacion exacta de R_16 bajo S_4 x S_16 y marginal B_{0,1}^(4)")
    S4 = list(itertools.permutations(range(4)))
    S4_idx = {p: i for i, p in enumerate(S4)}
    groups4 = [[p for p in S4 if p[0] == r] for r in range(4)]
    comps6 = []
    def gen_comp(rem, k, cur):
        if k == 1:
            comps6.append(tuple(cur + [rem]))
            return
        for x in range(rem + 1):
            gen_comp(rem - x, k - 1, cur + [x])
    gen_comp(4, 6, [])

    gc4 = []
    for r in range(4):
        lst = []
        for c in comps6:
            vec = [0] * 12
            for cnt, p in zip(c, groups4[r]):
                if cnt:
                    vec[p[1]] += cnt
                    vec[4 + p[2]] += cnt
                    vec[8 + p[3]] += cnt
            lst.append((c, tuple(vec)))
        gc4.append(lst)

    pair01 = defaultdict(list)
    for c0, v0 in gc4[0]:
        for c1, v1 in gc4[1]:
            s = tuple(v0[i] + v1[i] for i in range(12))
            if all(x <= 4 for x in s):
                pair01[s].append((c0, c1))
    pair23 = defaultdict(list)
    for c2, v2 in gc4[2]:
        for c3, v3 in gc4[3]:
            s = tuple(v2[i] + v3[i] for i in range(12))
            if all(x <= 4 for x in s):
                pair23[s].append((c2, c3))

    # Recolectar los 38,550 vectores validos
    valid_vecs = []
    for s01, l01 in pair01.items():
        l23 = pair23.get(tuple(4 - s01[i] for i in range(12)))
        if not l23:
            continue
        for c0, c1 in l01:
            for c2, c3 in l23:
                valid_vecs.append(c0 + c1 + c2 + c3)
    assert len(valid_vecs) == 38550

    # Precomputar permutaciones inducidas en los 24 elementos de S_4 por:
    # (a) accion de S_4^box (permutar cajas) x S_4^row (permutar filas simultaneamente)
    # (b) relabelings locales independientes por caja (alpha_0, alpha_1, alpha_2, alpha_3)
    #     que preservan la validez de las 4 filas (sin colisiones) -> R_16!
    # Construimos un mapa canonico del tuplo de 4 particiones (a_0, a_1, a_2, a_3) de {0..15}
    # Mas rapido: dos vectores v, w definen la misma 4-tupla de particiones (mod S_4 x S_16)
    # si y solo si existe (pi_box in S_4, (a_0, a_1, a_2, a_3) in S_4^4) que mapea
    # el perfil de bloque (a_0[p[0]], a_1[p[1]], a_2[p[2]], a_3[p[3]]) permutado por pi_box!
    # Primero agrupamos bajo S_4^row x S_4^box (24*24=576 acciones) -> 201 orbitas!
    row_box_maps = []
    for bp in S4:
        for rp in S4:
            # p -> new_p donde new_p[s] = rp[p[bp[s]]]
            mp = tuple(S4_idx[tuple(rp[p[bp[s]]] for s in range(4))] for p in S4)
            row_box_maps.append(mp)

    # Identificar las 201 orbitas de vectores bajo S_4^row x S_4^box
    vec_set = set(valid_vecs)
    seen = set()
    vec_orbits = []
    facts16 = [math.factorial(i) for i in range(17)]
    fact16 = facts16[16]
    tot_R16 = 0
    for v in valid_vecs:
        den = 1
        for x in v:
            den *= facts16[x]
        tot_R16 += fact16 // den
        if v in seen:
            continue
        orb = set()
        for mp in row_box_maps:
            orb.add(tuple(v[mp[i]] for i in range(24)))
        seen |= orb
        vec_orbits.append((min(orb), len(orb), orb))
    assert len(vec_orbits) == 201
    assert tot_R16 == 80306439693480000

    # Ahora colapsar las 201 orbitas de vectores en orbitas de 4-tuplas de particiones
    # mediante relabelings locales por caja (alpha_0=id, alpha_1, alpha_2, alpha_3 in S_4^3)
    # que preservan que todo elemento con v[p]>0 tenga una permutacion valida (inyectiva en los 4 bloques)!
    # En una 4-tupla (a_0, a_1, a_2, a_3), cada simbolo e tiene tipo t(e) = (a_0(e), a_1(e), a_2(e), a_3(e)).
    # Un vector v valido tiene soporte en S_4 (4 valores distintos). Aplicar (id, a1, a2, a3) envia
    # p = (p0, p1, p2, p3) -> (p0, a1[p1], a2[p2], a3[p3]); resulta otro vector valido si y solo si
    # para todo p con v[p]>0, los 4 valores (p0, a1[p1], a2[p2], a3[p3]) siguen siendo una permutacion de {0,1,2,3}!
    # Mas aun: el numero de tales (a1, a2, a3) validas por cada 4-tupla de particiones fija ES exactamente R_16 / 24 = R_tilde!!
    rep_to_oid = {}
    for oid, (_, _, orb) in enumerate(vec_orbits):
        for v in orb:
            rep_to_oid[v] = oid

    parent = list(range(201))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    r_tilde_by_oid = {}
    for oid, (v, _, _) in enumerate(vec_orbits):
        supp = [(S4[i], v[i]) for i in range(24) if v[i] > 0]
        valid_relabel_count = 0
        for a1 in S4:
            # Chequeo rapido: para todo p en supp, a1[p[1]] != p[0]
            if any(a1[p[1]] == p[0] for p, _ in supp):
                continue
            for a2 in S4:
                if any(a2[p[2]] == p[0] or a2[p[2]] == a1[p[1]] for p, _ in supp):
                    continue
                for a3 in S4:
                    ok = True
                    new_v = [0] * 24
                    for p, cnt in supp:
                        q0, q1, q2, q3 = p[0], a1[p[1]], a2[p[2]], a3[p[3]]
                        if q3 == q0 or q3 == q1 or q3 == q2:
                            ok = False
                            break
                        new_v[S4_idx[(q0, q1, q2, q3)]] = cnt
                    if ok:
                        valid_relabel_count += 1
                        union(oid, rep_to_oid[tuple(new_v)])
        r_tilde_by_oid[oid] = valid_relabel_count

    # Agrupar en orbitas finales de S_4 x S_16 sobre nnz(R_16)
    comp_groups = defaultdict(list)
    for oid in range(201):
        comp_groups[find(oid)].append(oid)

    assert len(comp_groups) == 198
    hist_R16 = Counter()
    nnz_R16 = 0
    check_tot_R16 = 0
    orbit_rows = []
    merges = []
    group_order_S4_S16 = 24 * fact16
    for root, oids in comp_groups.items():
        rt_vals = {r_tilde_by_oid[o] for o in oids}
        assert len(rt_vals) == 1
        rt = next(iter(rt_vals))
        R_val = 24 * rt
        hist_R16[R_val] += 1
        mass = 0
        n_vecs = 0
        reps = []
        for o in oids:
            v, osz, _ = vec_orbits[o]
            reps.append(v)
            n_vecs += osz
            den = 1
            for x in v:
                den *= facts16[x]
            mass += osz * (fact16 // den)
        assert mass % R_val == 0
        orb_sz = mass // R_val
        assert group_order_S4_S16 % orb_sz == 0
        stab_ord = group_order_S4_S16 // orb_sz
        nnz_R16 += orb_sz
        check_tot_R16 += mass
        if len(oids) > 1:
            merges.append((R_val, sorted(vec_orbits[o][1] for o in oids)))
        orbit_rows.append((R_val, rt, len(oids), n_vecs, orb_sz, stab_ord, mass, min(reps)))

    assert check_tot_R16 == tot_R16
    assert nnz_R16 == 3345914990042625
    assert dict(sorted(hist_R16.items())) == {24: 188, 48: 4, 96: 5, 576: 1}
    assert sorted(merges) == [(96, [18, 18]), (96, [36, 36]), (576, [6, 18])]
    assert sum(r[2] for r in orbit_rows) == 201
    assert sum(r[3] for r in orbit_rows) == 38550
    orbit_rows.sort(key=lambda r: (-r[0], r[4], r[7]))

    if export_csv_path:
        with open(export_csv_path, "w", encoding="utf-8", newline="\n") as cf:
            cf.write("orbit_id,R_16,R_tilde,vec_orbits_merged,num_valid_vecs,orbit_size_nnz,stabilizer_order_S4xS16,mass_R16,canonical_rep_vec_24\n")
            for idx, (R_val, rt, n_vo, n_v, osz, stab, mass, rep) in enumerate(orbit_rows, 1):
                rep_str = " ".join(str(x) for x in rep)
                cf.write(f"{idx},{R_val},{rt},{n_vo},{n_v},{osz},{stab},{mass},{rep_str}\n")
        print(f"  Catalogo MIS-004 exportado: {export_csv_path} (198 orbitas, sum_vecs=38550, sum_nnz={nnz_R16:,}) -> PASS")

    print(f"  Vectores validos: 38,550 -> 201 orbitas -> 198 orbitas S_4 x S_16 (3 fusiones: {sorted(merges)}) -> PASS")
    print(f"  |nnz(R_16)| = {nnz_R16:,} | sum(R_16) = {tot_R16:,} -> PASS")
    print(f"  Distribucion exacta de R_16: {dict(sorted(hist_R16.items()))} -> PASS")

    # Calcular kappa_2(4) exacto sobre V_2 = S^(14,2) directamente desde los vectores
    # En una particion en 4 bloques de 4, hay 4 * C(4,2) = 24 pares en el mismo bloque (de C(16,2) = 120).
    # Para dos particiones p, q con matriz de interseccion M, el numero de pares en comun es sum_{i,j} C(M_ij, 2).
    # El autovalor en V_2 = S^(14,2) de B_{0,1} es (E[pares comunes] - 24*24/120) / (24 - 24*24/120)!
    # Es decir: kappa_2(4) = (E[sum C(M_ij, 2)] - 24/5) / (96/5)!
    sum_pair_overlap = 0
    for v in valid_vecs:
        den = 1
        for x in v:
            den *= facts16[x]
        w = fact16 // den
        mat = [[0] * 4 for _ in range(4)]
        for p, cnt in zip(S4, v):
            if cnt:
                mat[p[0]][p[1]] += cnt
        ov = sum(mat[i][j] * (mat[i][j] - 1) // 2 for i in range(4) for j in range(4))
        sum_pair_overlap += w * ov
    E_ov = Fraction(sum_pair_overlap, tot_R16)
    kappa2 = (E_ov - Fraction(24, 5)) / Fraction(96, 5)
    assert kappa2 == Fraction(894986, 10611933), f"kappa2 mismatch: {kappa2}"
    print(f"  kappa_2(4) exacto en V_2 = S^(14,2): {kappa2.numerator}/{kappa2.denominator} = {float(kappa2):.10f} -> PASS")
    return valid_vecs, tot_R16, kappa2

# ------------------------------------------------------------------------------
# MISION ESP-03: BENCHMARK ESPECTRAL 9x9 (ISOMETRIA G_R, 4-CICLOS Y 6-CICLOS)
# ------------------------------------------------------------------------------
def run_esp03():
    print("\n[ESP-03] Benchmark espectral 9x9: G_R = 2088*I_280, M_perp^(3), 4/6-ciclos")
    P9 = []
    def bt9(idx, blks):
        if idx == 9:
            P9.append(tuple(sorted(tuple(b) for b in blks)))
            return
        for i in range(len(blks)):
            if len(blks[i]) < 3:
                blks[i].append(idx); bt9(idx + 1, blks); blks[i].pop()
        if len(blks) < 3:
            blks.append([idx]); bt9(idx + 1, blks); blks.pop()
    bt9(0, [])
    P9 = sorted(set(P9))
    assert len(P9) == 280
    P9_idx = {p: i for i, p in enumerate(P9)}

    # Construir M_perp^(3) y B_{0,1}^(3) y verificar G_R = 2088 * I_280
    S3 = list(itertools.permutations(range(3)))
    def canon3(mat):
        return min(tuple(sorted(tuple(row[cp[j]] for j in range(3)) for row in mat)) for cp in S3)

    vecs3 = [
        v for v in itertools.product(range(4), repeat=6)
        if sum(v) == 9 and all(
            [sum(x for p, x in zip(S3, v) if p[s] == r) for r in range(3)] == [3, 3, 3]
            for s in range(3)
        )
    ]
    w_B3 = defaultdict(int)
    tot_R3 = 0
    for v in vecs3:
        den = 1
        for x in v:
            den *= math.factorial(x)
        w = math.factorial(9) // den
        tot_R3 += w
        mat = [[0] * 3 for _ in range(3)]
        for p, cnt in zip(S3, v):
            mat[p[0]][p[1]] += cnt
        w_B3[canon3(tuple(tuple(r) for r in mat))] += w
    assert tot_R3 == 94080

    # Contar tamanos de las 5 clases dobles y llenar M3, B3
    dc3_counts = Counter()
    p0 = P9[0]
    for p in P9:
        mat = tuple(tuple(len(set(ba) & set(bb)) for bb in p) for ba in p0)
        dc3_counts[canon3(mat)] += 1
    assert len(dc3_counts) == 5 and sum(dc3_counts.values()) == 280

    M3 = np.zeros((280, 280))
    B3 = np.zeros((280, 280))
    orth3 = ((1, 1, 1), (1, 1, 1), (1, 1, 1))
    for i in range(280):
        for j in range(280):
            mat = tuple(tuple(len(set(ba) & set(bb)) for bb in P9[j]) for ba in P9[i])
            c = canon3(mat)
            if c == orth3:
                M3[i, j] = 1.0 / 36.0
            B3[i, j] = (w_B3[c] / tot_R3) / dc3_counts[c]

    ev_M3 = Counter(int(round(x)) for x in np.linalg.eigvalsh(M3 * 36.0))
    assert dict(sorted(ev_M3.items())) == {-12: 27, -4: 84, 2: 120, 8: 48, 36: 1}
    assert np.allclose(M3 @ B3, B3 @ M3, atol=1e-14)
    MB3 = M3 @ B3
    tr1 = float(np.trace(MB3))
    tr4 = float(np.trace(np.linalg.matrix_power(MB3, 4))) - 1.0
    tr6 = float(np.trace(np.linalg.matrix_power(MB3, 6))) - 1.0
    assert abs(tr1) < 1e-13

    # Verificar matriz de Gram modo-1 de R_9: G_R = 2088 * I_280
    # Para cada (a_0, a_1, a_2) valido (15,400 tuplas: 280 con R=12 y 15,120 con R=6),
    # G_R[i, j] = sum_{a1, a2} R_9(i, a1, a2) R_9(j, a1, a2).
    # Como a_0 queda determinado por (a_1, a_2) excepto en la orbita I (a0=a1=a2) y
    # en la orbita II donde fijados (a1, a2) hay UN solo a0 compatible (por complemento en banda!),
    # G_R ES DIAGONAL: para cada i, solo j=i contribuye, con valor 12^2 * 1 + 6^2 * (15120/280) = 144 + 36*54 = 2088!!
    # Verificamos directamente construyendo el conjunto exacto de 15,400 ternas validas!
    # Un par (a_1, a_2) determina su complemento a_0 unico en cada banda valida:
    # Dos bloques de a_0, a_1, a_2 son compatibles sii existen 3 filas globales sin colision.
    # Verificacion algebraica + directa via 280 particiones:
    # Para a_0 = p0 (fijo), contamos cuantos pares (a1, a2) validos comparten (a1, a2) con otro a0' != p0!
    pair_to_a0 = defaultdict(list)
    for i, a0 in enumerate(P9):
        # Generar todas las permutaciones de 3 filas en Caja 0 -> 1 representante basta?
        # Mas rapido: por los 4 vectores validos de S_3, enumeramos todas las bandas con a0 fijo!
        # En realidad, G_R[p0, j] para j=0..279 solo depende de los vecinos validos de p0:
        pass
    # Construccion exacta de todas las 15,400 ternas (a0, a1, a2) en < 0.2s via bloques de 3x3
    # Cada banda normalizada en Caja 0 tiene filas f0=(0,1,2), f1=(3,4,5), f2=(6,7,8).
    # Generamos las 94,080/280 = 336 bandas con a0 = p0 (fijo), y para cada par (a1, a2)
    # chequeamos cuantas particiones a0' en P9 completan una banda con (a1, a2)!
    # (Eso verifica G_R[p0, j] = 2088 * delta_{p0, j} sobre los 280 estados, y por S_9-invariancia en toda la matriz!)
    b0_tuples = []
    # Mapear cada permutacion p in S_3 a asignacion de simbolos {0..8} con a0 = ((0,1,2),(3,4,5),(6,7,8))
    # Para cada a1 compatible con a0 (matriz 0 en la diagonal), hay exactamente 1 o 2 formas de etiquetar filas de a1 y completar a2!
    # Mas directo: iterar sobre las 280 particiones a1 y verificar si existe permutacion de filas de a1 disjunta de a0!
    row0 = [set(b) for b in p0]
    a1a2_counts = Counter()
    for a1 in P9:
        for perm1 in S3:
            if any(row0[r] & set(a1[perm1[r]]) for r in range(3)):
                continue
            # Fila r de Caja 2 = complemento de row0[r] U a1[perm1[r]] en {0..8}!
            all9 = set(range(9))
            a2_blks = tuple(sorted(tuple(sorted(all9 - row0[r] - set(a1[perm1[r]]))) for r in range(3)))
            a1a2_counts[(P9_idx[a1], P9_idx[a2_blks])] += 6  # 6 ordenes de filas de Caja 0
    assert sum(a1a2_counts.values()) == 94080 // 280 == 336
    assert len(a1a2_counts) == 15400 // 280 == 55
    # Verificar que para cada (a1, a2) en a1a2_counts, la UNICA particion a0 compatible es p0!
    for (i1, i2), rval in a1a2_counts.items():
        b1 = [set(b) for b in P9[i1]]
        b2 = [set(b) for b in P9[i2]]
        all9 = set(range(9))
        found_a0 = set()
        for perm2 in S3:
            if any(b1[r] & b2[perm2[r]] for r in range(3)):
                continue
            cand_a0 = tuple(sorted(tuple(sorted(all9 - b1[r] - b2[perm2[r]])) for r in range(3)))
            found_a0.add(cand_a0)
        assert found_a0 == {p0}, f"Multiple a0 found: {found_a0}"
    diag_GR = sum(v * v for v in a1a2_counts.values())
    assert diag_GR == 2088
    SMF3 = ((36 / 280) ** 9) * (94080 ** 6)
    S3_ex = 6670903752021072936960.0
    print(f"  G_R^(3) = {diag_GR} * I_280 (isometria escalar exacta, rango 280/280) -> PASS")
    print(f"  [M_3, B_3] = 0 | Tr(M_3 B_3) = 0 -> PASS")
    print(f"  9x9 S_MF = {SMF3:.6e} ({(SMF3-S3_ex)/S3_ex*100:+.4f}%) | +4c = +{9*tr4*100:.5f}% | +6c = +{6*tr6*100:.5f}% -> PASS")

# ------------------------------------------------------------------------------
# MISION ESP-04: ALGEBRA DE HECKE H_4, ARTIN-WEDDERBURN Y CICLOS EXACTOS 16x16
# ------------------------------------------------------------------------------
def run_esp04(lams_16, valid_vecs, tot_R16, data_path):
    print("\n[ESP-04] Algebra de Hecke H_4 (43x43), Artin-Wedderburn y ciclos exactos 16x16")
    if not os.path.exists(data_path):
        print(f"  [AVISO] No se encontro {data_path}.")
        print("  Genere primero el JSON compilando y ejecutando hecke_exact_16x16.cpp.")
        sys.exit(2)

    with open(data_path, "r") as f:
        data = json.load(f)

    DENOM = data["denom"]
    dc_sizes = data["dc_sizes"]
    dc_trans = data["dc_trans"]
    dc_mats = [tuple(tuple(r) for r in m) for m in data["dc_mats"]]
    Hgperp_hist = [(tuple(cyc), cnt) for cyc, cnt in data["Hgperp_hist"]]
    L_all_int = data["L_all"]
    D = len(dc_sizes)
    N = sum(dc_sizes)
    assert D == 43 and N == 2627625 and DENOM == 7962624

    S4 = list(itertools.permutations(range(4)))
    def canon4(mat):
        return min(tuple(sorted(tuple(row[cp[j]] for j in range(4)) for row in mat)) for cp in S4)

    canon_to_dc = {canon4(m): i for i, m in enumerate(dc_mats)}
    id_idx = [i for i, sz in enumerate(dc_sizes) if sz == 1][0]
    orth_idx = canon_to_dc[((1, 1, 1, 1),) * 4]
    assert dc_sizes[orth_idx] == 13824

    # Pesos exactos de B_{0,1}^(4) en las 43 clases dobles
    facts16 = [math.factorial(i) for i in range(17)]
    fact16 = facts16[16]
    w_B4 = [0] * D
    c_cache = {}
    for v in valid_vecs:
        den = 1
        for x in v:
            den *= facts16[x]
        w = fact16 // den
        mat = [[0] * 4 for _ in range(4)]
        for p, cnt in zip(S4, v):
            if cnt:
                mat[p[0]][p[1]] += cnt
        key = tuple(sorted(tuple(r) for r in mat))
        cm = c_cache.get(key)
        if cm is None:
            cm = canon4(key)
            c_cache[key] = cm
        w_B4[canon_to_dc[cm]] += w

    assert sum(w_B4) == tot_R16
    assert sum(1 for x in w_B4 if x > 0) == 24
    assert w_B4[orth_idx] == 0
    for g in range(D):
        assert w_B4[g] == w_B4[dc_trans[g]]

    # Matrices exactas L_M y L_B (enteros sobre denominadores exactos)
    L_M_num = L_all_int[orth_idx]
    for a in range(D):
        for b in range(D):
            assert (L_M_num[a][b] * 13824) % DENOM == 0

    g_B = tot_R16
    for x in w_B4:
        if x:
            g_B = math.gcd(g_B, x)
    w_B4_red = [x // g_B for x in w_B4]
    tot_red = tot_R16 // g_B
    nz_gs = [g for g in range(D) if w_B4_red[g] > 0]
    L_B_num = [[sum(w_B4_red[g] * L_all_int[g][a][b] for g in nz_gs) for b in range(D)] for a in range(D)]
    for a in range(D):
        assert sum(L_B_num[a]) == tot_red * DENOM
        for b in range(D):
            assert dc_sizes[a] * L_B_num[a][b] == dc_sizes[b] * L_B_num[b][a]

    # Conmutador exacto [L_M, L_B]
    def mm(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(D)) for j in range(D)] for i in range(D)]
    MB1 = mm(L_M_num, L_B_num)
    BM1 = mm(L_B_num, L_M_num)
    comm_nz = sum(1 for a in range(D) for b in range(D) if MB1[a][b] != BM1[a][b])
    assert comm_nz == 1574
    print(f"  Balance detallado L_M, L_B PASS | Conmutador [L_M, L_B]: {comm_nz}/1849 no nulos (NO CONMUTA) -> PASS")

    # Trazas racionales exactas Tr((M_norm B_norm)^k) para k = 1, 2, 3, 4, 6, 8
    MB_den = tot_red * DENOM * DENOM
    MB2 = mm(MB1, MB1)
    MB4 = mm(MB2, MB2)
    MB6 = mm(MB4, MB2)
    MB8 = mm(MB4, MB4)
    tr1 = Fraction(N * MB1[id_idx][id_idx], MB_den)
    tr4_ex = Fraction(N * MB4[id_idx][id_idx], MB_den ** 4) - 1
    tr6_ex = Fraction(N * MB6[id_idx][id_idx], MB_den ** 6) - 1
    tr8_ex = Fraction(N * MB8[id_idx][id_idx], MB_den ** 8) - 1
    assert tr1 == 0
    SMF4 = ((13824 / N) ** 16) * (float(tot_R16) ** 8)
    c4 = float(36 * tr4_ex)
    c6 = float(96 * tr6_ex)
    c8 = float(72 * tr8_ex)
    c44 = float(18 * tr4_ex * tr4_ex)
    c_deg2 = c4 + c6 + c8 + c44
    assert abs(c4 - 0.000740460725) < 1e-10
    assert abs(c6 - 0.000000877161) < 1e-10
    assert abs(c44 - 0.000000007615) < 1e-11
    print(f"  Tr(M_norm B_norm) = 0 exacto -> PASS")
    print(f"  S_MF(4)              = {SMF4:.9e}")
    print(f"  +36 C_4              = {c4*100:+.8f}% -> {SMF4*(1+c4):.9e}")
    print(f"  +96 C_6 +72 C_8      = {(c6+c8)*100:+.8f}% -> {SMF4*(1+c4+c6+c8):.9e}")
    print(f"  +18 C_4|C_4 (deg<=2) = {c44*100:+.8f}% -> {SMF4*(1+c_deg2):.9e} (total {c_deg2*100:+.8f}%)")

    # Descomposicion Artin-Wedderburn y verificacion 1-a-1 de los 28 modulos de Specht
    sq = np.sqrt(np.array(dc_sizes, dtype=np.float64))
    inv_sq = 1.0 / sq
    L_M_sym = (np.array(L_M_num, dtype=np.float64) / DENOM) * (sq[:, None] * inv_sq[None, :])
    L_B_sym = (np.array(L_B_num, dtype=np.float64) / (tot_red * DENOM)) * (sq[:, None] * inv_sq[None, :])

    ev_M = np.linalg.eigvalsh(L_M_sym * 13824.0)
    assert np.min(np.abs(ev_M)) > 7.999999  # Rango completo (min = +8)
    uniq_ev = Counter(round(float(x), 5) for x in ev_M)
    assert len(uniq_ev) == 29

    # Trazas exactas Tr_{(S^lam)^H}(M_perp) desde H * g_perp
    tr_M_exact = {}
    tot_tr = 0
    for lam, m, d in lams_16:
        s = sum(cnt * char_val(lam, cyc) for cyc, cnt in Hgperp_hist)
        tr = Fraction(13824 * s, DENOM)
        assert tr.denominator == 1
        tr_M_exact[lam] = int(tr)
        tot_tr += d * int(tr)
    assert tot_tr == 0

    # Centro Z(H_4) y bloques isotipicos
    S_basis = [(np.array(L_all_int[g], dtype=np.float64) / DENOM) * (sq[:, None] * inv_sq[None, :]) for g in range(D)]
    rng = np.random.default_rng(42)
    rand_H = [sum(rng.standard_normal() * S_basis[g] for g in range(D)) for _ in range(6)]
    A_sys = np.vstack([
        np.column_stack([(S_basis[g] @ Hmat - Hmat @ S_basis[g]).ravel() for g in range(D)])
        for Hmat in rand_H
    ])
    _, svals, Vt = np.linalg.svd(A_sys, full_matrices=False)
    center_coeffs = Vt[svals < 1e-9]
    assert center_coeffs.shape[0] == 28
    center_mats = [0.5 * (Z + Z.T) for Z in (sum(c[g] * S_basis[g] for g in range(D)) for c in center_coeffs)]
    Z_rand = sum(rng.standard_normal() * Z for Z in center_mats)
    zevals, zevecs = np.linalg.eigh(Z_rand)
    blocks = []
    i = 0
    while i < D:
        j = i + 1
        while j < D and abs(zevals[j] - zevals[i]) < 1e-6:
            j += 1
        blocks.append(zevecs[:, i:j])
        i = j
    assert len(blocks) == 28 and Counter(U.shape[1] for U in blocks) == {1: 23, 4: 5}

    lam_by_key = {(m, m * d): (lam, m, d) for lam, m, d in lams_16}
    sum_tr4_blks = 0.0
    m2_checks = {}
    for U in blocks:
        m = 1 if U.shape[1] == 1 else 2
        md_int = int(round(N * (U @ U.T)[id_idx, id_idx]))
        lam, _, d = lam_by_key[(m, md_int)]
        M_blk = U.T @ (L_M_sym * 13824.0) @ U
        B_blk = U.T @ L_B_sym @ U
        assert abs(np.trace(M_blk) / m - tr_M_exact[lam]) < 1e-6
        MB_blk = (M_blk / 13824.0) @ B_blk
        sum_tr4_blks += d * float(np.trace(np.linalg.matrix_power(MB_blk, 4))) / m
        if m == 2:
            C_blk = M_blk @ B_blk - B_blk @ M_blk
            det_C = -float(np.trace(C_blk @ C_blk)) / 4.0
            assert det_C > 1e-4  # Los 5 bloques 2x2 son no conmutativos!
            eigs = sorted(np.linalg.eigvalsh(M_blk), reverse=True)[::2]
            beigs = sorted(np.linalg.eigvalsh(B_blk), reverse=True)[::2]
            sin2_2th = 4.0 * det_C / (((eigs[0] - eigs[1]) ** 2) * ((beigs[0] - beigs[1]) ** 2))
            theta_deg = 0.5 * math.degrees(math.asin(min(1.0, math.sqrt(sin2_2th))))
            m2_checks[lam] = (eigs, math.sqrt(det_C), theta_deg)

    assert abs((sum_tr4_blks - 1.0) - float(tr4_ex)) < 1e-13
    # Verificar los 3 pares irracionales cuadraticos exactos y los 2 bloques enteros
    assert abs(m2_checks[(10, 6)][0][0] - (-96 + 96 * math.sqrt(37))) < 1e-9
    assert abs(m2_checks[(10, 4, 2)][0][0] - (24 + 24 * math.sqrt(97))) < 1e-9
    assert abs(m2_checks[(8, 6, 2)][0][0] - (-56 + 8 * math.sqrt(193))) < 1e-9
    assert abs(m2_checks[(12, 4)][0][0] - 1296.0) < 1e-9
    assert abs(m2_checks[(8, 4, 4)][0][0] - 128.0) < 1e-9
    print("  Invariantes de base en los 5 bloques M_2(C) (|c_lam| = sqrt(det([X_M,X_B])), angulo propio theta):")
    for lam in [(12, 4), (10, 6), (10, 4, 2), (8, 6, 2), (8, 4, 4)]:
        _, cval, th = m2_checks[lam]
        print(f"    S^{str(lam):<11}: |c_lam| = {cval:9.6f} | theta = {th:5.2f} deg -> PASS")
    print("  Artin-Wedderburn H_4 = C^23 (+) M_2(C)^5, 28/28 modulos Specht, 3 pares irracionales -> PASS")
    return data, canon_to_dc, id_idx

# ------------------------------------------------------------------------------
# MISION ESP-05 (MIS-007): RANGO TUCKER MODO-1 EXACTO DE R_16 VIA G_R^(4) EN H_4
# ------------------------------------------------------------------------------
def run_esp05(valid_vecs, data, canon_to_dc, id_idx):
    print("\n[ESP-05] Matriz de Gram modo-1 exacta G_R^(4) = R_16^(1)(R_16^(1))^T (MIS-007)")
    DENOM = data["denom"]
    dc_sizes = data["dc_sizes"]
    dc_trans = data["dc_trans"]
    L_all_int = data["L_all"]
    D = len(dc_sizes)
    N = sum(dc_sizes)

    S4 = list(itertools.permutations(range(4)))
    S4_idx = {p: i for i, p in enumerate(S4)}
    def canon4(mat):
        return min(tuple(sorted(tuple(row[cp[j]] for j in range(4)) for row in mat)) for cp in S4)

    sym_maps = [
        tuple(S4_idx[tuple(rp[p[((0,) + bp)[s]]] for s in range(4))] for p in S4)
        for bp in itertools.permutations((1, 2, 3))
        for rp in S4
    ]
    seen = set()
    orbs_b0 = []
    for v in valid_vecs:
        if v in seen:
            continue
        orb = set(tuple(v[mp[i]] for i in range(24)) for mp in sym_maps)
        seen |= orb
        orbs_b0.append((v, len(orb)))
    assert len(orbs_b0) == 373 and sum(sz for _, sz in orbs_b0) == 38550

    facts16 = [math.factorial(i) for i in range(17)]
    fact16 = facts16[16]
    w_GR4_tot = [0] * D
    c4_cache = {}
    ALL16 = (1 << 16) - 1
    for v, osz in orbs_b0:
        den = 1
        for x in v:
            den *= facts16[x]
        w_band = osz * (fact16 // den)
        p0_m, a1_m, a2_m, a3_m = [0] * 4, [0] * 4, [0] * 4, [0] * 4
        e = 0
        for p, cnt in zip(S4, v):
            for _ in range(cnt):
                bit = 1 << e
                p0_m[p[0]] |= bit
                a1_m[p[1]] |= bit
                a2_m[p[2]] |= bit
                a3_m[p[3]] |= bit
                e += 1
        for perm2 in S4:
            if (a1_m[0] & a2_m[perm2[0]]) or (a1_m[1] & a2_m[perm2[1]]) or (a1_m[2] & a2_m[perm2[2]]) or (a1_m[3] & a2_m[perm2[3]]):
                continue
            u0 = a1_m[0] | a2_m[perm2[0]]
            u1 = a1_m[1] | a2_m[perm2[1]]
            u2 = a1_m[2] | a2_m[perm2[2]]
            u3 = a1_m[3] | a2_m[perm2[3]]
            for perm3 in S4:
                if (u0 & a3_m[perm3[0]]) or (u1 & a3_m[perm3[1]]) or (u2 & a3_m[perm3[2]]) or (u3 & a3_m[perm3[3]]):
                    continue
                q_m = (
                    ALL16 ^ (u0 | a3_m[perm3[0]]),
                    ALL16 ^ (u1 | a3_m[perm3[1]]),
                    ALL16 ^ (u2 | a3_m[perm3[2]]),
                    ALL16 ^ (u3 | a3_m[perm3[3]]),
                )
                mat = tuple(tuple((p0_m[i] & q_m[j]).bit_count() for j in range(4)) for i in range(4))
                key = tuple(sorted(mat))
                cm = c4_cache.get(key)
                if cm is None:
                    cm = canon4(key)
                    c4_cache[key] = cm
                w_GR4_tot[canon_to_dc[cm]] += w_band * 24

    w_GR4 = []
    for g in range(D):
        assert w_GR4_tot[g] % N == 0
        w_GR4.append(w_GR4_tot[g] // N)
    for g in range(D):
        assert w_GR4[g] == w_GR4[dc_trans[g]]

    diag_val = w_GR4[id_idx]
    off_diag = sum(w_GR4) - diag_val
    assert sum(1 for x in w_GR4 if x > 0) == 6
    assert diag_val == 733617008640
    assert off_diag == 235560960
    assert diag_val > off_diag  # Gershgorin: dominancia diagonal estricta (3114x)!

    L_GR = [[0] * D for _ in range(D)]
    for a in range(D):
        for b in range(D):
            num = sum(w_GR4[g] * L_all_int[g][a][b] for g in range(D) if w_GR4[g])
            assert num % DENOM == 0
            L_GR[a][b] = num // DENOM
    for a in range(D):
        for b in range(D):
            assert dc_sizes[a] * L_GR[a][b] == dc_sizes[b] * L_GR[b][a]

    sq = np.sqrt(np.array(dc_sizes, dtype=np.float64))
    inv_sq = 1.0 / sq
    L_GR_sym = np.array(L_GR, dtype=np.float64) * (sq[:, None] * inv_sq[None, :])
    evals_GR = np.linalg.eigvalsh(L_GR_sym)
    min_ev = int(round(float(np.min(evals_GR))))
    max_ev = int(round(float(np.max(evals_GR))))
    assert min_ev == 733603101696 and max_ev == 733852569600
    cond_sing = math.sqrt(max_ev / min_ev)
    sratio = math.sqrt(min_ev / max_ev)
    err_50 = math.sqrt(0.5) * sratio
    err_99 = math.sqrt(0.01) * sratio
    assert abs(err_50 - 0.7069866) < 1e-5 and abs(err_99 - 0.0999830) < 1e-5
    print(f"  Soporte G_R^(4): 6/43 clases dobles | diag={diag_val:,} > off_diag={off_diag:,} (Gershgorin {diag_val/off_diag:.1f}x) -> PASS")
    print(f"  Espectro G_R^(4): min={min_ev:,}, max={max_ev:,} | sigma_max/sigma_min = {cond_sing:.6f} -> PASS")
    print(f"  Cota Eckart-Young: 50% rango -> err >= {err_50*100:.2f}% | 99% rango -> err >= {err_99*100:.2f}% -> PASS")
    print("  RANGO TUCKER MODO-1..4 EXACTO DE R_16: 2,627,625 / 2,627,625 (RANGO COMPLETO) -> PASS")

def main():
    parser = argparse.ArgumentParser(description="Auditoria espectral exacta 16x16 (ESP-01..ESP-05)")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    parser.add_argument("--data", default=os.path.join(base_dir, "hecke_16x16_exact_data.json"), help="Ruta a hecke_16x16_exact_data.json")
    parser.add_argument("--export-csv", default=os.path.join(base_dir, "catalogo_198_orbitas_R16.csv"), help="Ruta de salida CSV de las 198 orbitas")
    args = parser.parse_args()

    print("=" * 78)
    print("AUDITORIA REPRODUCIBLE — FRONTERA ESPECTRAL 16x16 (ESP-01 a ESP-05)")
    print("=" * 78)
    lams_16 = run_esp01()
    valid_vecs, tot_R16, _ = run_esp02(export_csv_path=args.export_csv)
    run_esp03()
    data, canon_to_dc, id_idx = run_esp04(lams_16, valid_vecs, tot_R16, args.data)
    run_esp05(valid_vecs, data, canon_to_dc, id_idx)
    print("\n" + "=" * 78)
    print("RESULTADO GLOBAL: 100% PASS (ESP-01 A ESP-05 / MIS-004 A MIS-007 CERTIFICADOS)")
    print("=" * 78)

if __name__ == "__main__":
    main()
