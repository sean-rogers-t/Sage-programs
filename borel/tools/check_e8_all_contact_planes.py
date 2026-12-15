"""Exact integer checks for the two-plane obstruction in E8_ALL_CONTACT_GAP.md.

The cost vectors use the alphabet ABCDEFGHI12345678 for -8,-7,...,8.
The text lists costs on the simple roots, not on the greedy basis.
"""
from collections import Counter
from itertools import product
import sympy as sp

TABLE = """12 AI121112
13 H1GI2III
14 A68C2111
15 A611D212
16 A6112F12
17 F2II12IH
18 F2II1I2I
23 8IA31111
24 6I1B2211
25 4I22A322
26 2I231A23
27 1II1I1F2
28 2I12111A
34 87AB3111
35 86A2D211
36 86A22F11
37 86A221G1
38 43E11I2H
45 583AB321
46 682A3E21
47 132F11HI
48 I23F1I1H
56 I12IGHII
57 2741A8D3
58 I211F32F
67 I11IIHHI
68 I22I1F2H
78 I11IIIHH
123 IIB21111
124 AI8D1111
125 AI17E111
126 AI125F11
127 AI1214G1
128 AI12113H
134 I6BC2111
135 I6B1D211
136 I1B12F12
137 H2FI12IH
138 H2FI1I2I
145 A58DB321
146 A68C2F11
147 A68C21G1
148 E33F1I2H
156 A422IB23
157 FII3G1HI
158 F1I2GI2H
167 A4222IB2
168 F3II2G2H
178 F2II12IH
234 7IBC2111
235 8IA3E111
236 8IA31F11
237 8IA311G1
238 3HF1II2H
245 5I2BC221
246 6I1B2E21
247 1I2F11HI
248 1I2F1I1H
256 3I23AB32
257 3I32A3E2
258 1II2F11H
267 2I132AB2
268 2I141A2D
278 1I1212AI
345 87ABC311
346 87AB3F11
347 87AB31G1
348 87AB311H
356 85A3EB42
357 31F2G1HI
358 3IF2GI2H
367 85A33HB3
368 42E12G1I
378 42E111HI
456 484ABC32
457 583AB3F2
458 583AB32H
467 583A4FB5
468 I23F2G1H
478 I23F11HH
567 I12IGHHI
568 I12IGG1H
578 1642A8EB
678 I11IIHHH
1234 IICD1111
1235 IIB2E111
1236 IIB21F11
1237 IIB211G1
1238 IIB2111H
1245 AI8EC311
1246 AI8D1F11
1247 AI8D11G1
1248 AI8D111H
1256 AI26GB24
1257 AI17E1G1
1258 FII2GI2H
1267 AI233HB2
1268 EII12G2H
1278 AI2211IB
1345 I6BCD211
1346 I6BC2F11
1347 I6BC21G1
1348 I6BC211H
1356 I5B2EC32
1357 I1F2G1HI
1358 I1F2GI1H
1367 I2B23IC2
1368 I2FI2G2H
1378 H2FI12IH
1456 A48EBC32
1457 A58DB3F2
1458 A58DB32H
1467 A58D3HB3
1468 E33F2G2H
1478 E33F11IH
1567 A332IBC2
1568 A323GB7E
1578 F1I2G1IH
1678 A4312IBC
2345 7IBCD211
2346 7IBC2F11
2347 7IBC21G1
2348 7IBC211H
2356 8IA4FB51
2357 3IF2G1HI
2358 3HF2GI2H
2367 8IA42HB4
2368 4HE12G2H
2378 3HF1I1IH
2456 4I3BCD22
2457 5I2BC2F2
2458 5I2BC22H
2467 5I2B3FC4
2468 1I2F2G1H
2478 1I2F11HH
2567 2I24ABC3
2568 2I33AB3F
2578 2I33A4FB
2678 2I123ABC
3456 87ABCD31
3457 87ABC3G1
3458 87ABC31H
3467 87AB4GC5
3468 13HF2G1H
3478 87AB41HC
3567 84A4FBC4
3568 84A3EB7G
3578 3IF2G1IH
3678 81A42HIC
4567 385ABCD3
4568 484ABC3G
4578 484AB4GC
4678 384A5GIC
5678 I12IGHHH
12345 IICDE111
12346 IICD1F11
12347 IICD11G1
12348 IICD111H
12356 IIB3FC41
12357 IIF2G1HI
12358 IIF2GI1H
12367 IIB32HC3
12368 IIE12G1H
12378 IIB311HC
12456 AI8FCD31
12457 AI8EC3G1
12458 AI8EC31H
12467 AI8E2HC3
12468 EI4F2G1H
12478 AI8E11HC
12567 AI35HBC2
12568 AI24HB7E
12578 FII2G1IH
12678 AI321HIC
13456 I6BCDE21
13457 I6BCD2G1
13458 I6BCD21H
13467 I6BC3GD4
13468 I3HF2G1H
13478 I6BC31HD
13567 I4B3FCD3
13568 I5B2EC3G
13578 I1F2G1HH
13678 I1B32ICD
14567 A38FBCD3
14568 A48EBC3G
14578 A48EB4GC
14678 F22G1HIH
15678 A341GBID
23456 7IBCDE21
23457 7IBCD2G1
23458 7IBCD21H
23467 7IBC3GD4
23468 1IHF2G1H
23478 7IBC31HD
23567 8IA5GBC5
23568 8DA4FB7H
23578 3HF2G1IH
23678 3HF11HIH
24567 3I4BCDE2
24568 4I3BCD2G
24578 4I3BC3GD
24678 4I3B4GCD
25678 2I15ABCD
34567 87ABCDE3
34568 87ABCD3H
34578 87ABC4HD
34678 87AB5HCD
35678 82A5GBID
45678 286ABCDE
123456 IICDEF11
123457 IICDE1G1
123458 IICDE11H
123467 IICD2GE3
123468 IIHF2G1H
123478 IICD21HE
123567 IIB4GCD4
123568 IIB3FC4H
123578 IIF2G1HH
123678 IIB41HCD
124567 AI8GCDE3
124568 AI8FCD3H
124578 AI8FC4HD
124678 AI8F1HCD
125678 AI42HBID
134567 I6BCDEF2
134568 I6BCDE2H
134578 I6BCD3HE
134678 I6BC4HDE
135678 I3B4GCDE
145678 A28GBCDE
234567 7IBCDEF2
234568 7IBCDE2H
234578 7IBCD3HE
234678 7IBC4HDE
235678 8FA6HBID
245678 2I5BCDEF
345678 87ABCDEF
1234567 IICDEFG1
1234568 IICDEF1H
1234578 IICDE2HF
1234678 IICD3HEF
1235678 IIB5HCDE
1245678 AI8HCDEF
1345678 I6BCDEFG
2345678 7IBCDEFG
12345678 IICDEFGH"""
costs = {
    S: ["ABCDEFGHI12345678".index(x) - 8 for x in p]
    for S, p in map(str.split, TABLE.splitlines())
}
nodes = tuple(range(8))
edges = "13 34 45 56 67 24 78".split()
adj = {
    i: tuple(j for j in nodes if str(1 + min(i, j)) + str(1 + max(i, j)) in edges)
    for i in nodes
}
C = sp.Matrix(8, 8, lambda i, j: 2 * (i == j) - int(int(j) in adj[int(i)]))
G = C.inv()
masks = [tuple(i for i, a in enumerate(v) if a) for v in product([0, 1], repeat=8)]
assert set(costs) == {"".join(str(i + 1) for i in I) for I in masks if len(I) >= 2}
# Construct positive roots by simple reflections.
roots = set()


def visit(v):
    if v in roots:
        return
    roots.add(v)
    for j in nodes:
        a = sum(v[i] for i in adj[j]) - 2 * v[j]
        if a > 0:
            w = list(v)
            w[j] += a
            visit(tuple(w))


for i in nodes:
    visit(tuple(int(i == j) for j in nodes))
assert len(roots) == 120


def weak_sign(vals):
    return min(vals) >= 0 and max(vals) > 0 or min(vals) < 0 and max(vals) <= 0


def check(S, p):
    active = [int(a) - 1 for a in S]

    def cost(v):
        return sum(a * b for a, b in zip(v, p))

    layer = sorted(
        (v for v in roots if sum(v[i] for i in active) == 1), key=lambda v: (cost(v), v)
    )
    B = []
    for v in layer:
        if sp.Matrix(B + [v]).rank() > len(B):
            B.append(v)
        if len(B) == 8:
            break
    X = sp.Matrix(B)
    assert abs(X.det()) == 1
    r = [-cost(v) for v in B]
    assert min(r) == 0 and r.count(0) >= 2
    V = X.inv()
    A = V.T * G[:, active]
    assert all(weak_sign(A.row(i)) for i in nodes)
    if r.count(0) == 2:
        assert weak_sign(A.row(0) + A.row(1))
    # Row j in G is the j-th fundamental weight.
    Cj = [A.row(i).T * A.row(i) for i in nodes]
    extra = []
    triplets = 0
    for v in layer:
        if v in B:
            continue
        m = [int(x) for x in sp.Matrix([v]) * V]
        h = cost(v)
        I = [i for i in nodes if m[i]]
        assert h == -sum(a * b for a, b in zip(m, r)) and sum(m) == 1
        mx = max(r[i] for i in I)
        assert min(h + r[i] for i in I) > 0
        q = min(h + r[i] + r[j] for i in I for j in I if i != j or m[i] != 1)
        assert q >= mx
        if q == mx:
            assert sorted(m) == [-1, 0, 0, 0, 0, 0, 1, 1]
            k = m.index(-1)
            i, j = [i for i in I if m[i] == 1]
            assert r[k] > max(r[i], r[j])
            Cj[k] -= A.row(i).T * A.row(j) + A.row(j).T * A.row(i)
            triplets += 1
        extra.append((h, q, mx, I))
    assert all(weak_sign(c) for c in Cj)
    # Produce integer lower bounds for every chain of substitutions.
    D = [min([q for h, q, mx, I in extra if i in I] + [1000]) for i in nodes]
    for _ in nodes:
        for h, q, mx, I in extra:
            for i in I:
                for j in I:
                    D[j] = min(D[j], D[i] + h + r[i])
    for h, q, mx, I in extra:
        for i in I:
            assert D[i] <= q and D[i] + h + r[i] > mx
            for j in I:
                assert D[j] <= D[i] + h + r[i]
    return len(extra), triplets, r.count(0)


if __name__ == "__main__":
    rows = [check(S, p) for S, p in costs.items()]
    print(len(rows), "supports,", sum(a > 0 for a, b, c in rows), "mixed.")
    print(
        sum(a for a, b, c in rows),
        "extra roots,",
        sum(b for a, b, c in rows),
        "leading transitions.",
    )
    print("Tie sizes", sorted(Counter(c for a, b, c in rows).items()))
