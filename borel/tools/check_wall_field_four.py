"""Certify the E quartets containing two or three ends, under Python with SymPy.

Ranks are optional arguments. Pass --discover to repeat the search on the
selected paths. IDs and reflections use zero-based indexing after the rank.
"""
from check_wall_field_interior import *


def four(r, I, o, node):
    edge, path, words, extra = o
    B, W, k = project_data(r, I, o)
    other = next(i for i in I if i not in edge and i != node)
    assert node in (0, 1, r - 1) and other in (0, 1, r - 1)
    free = [i - int(i > path[0]) for i in [node, other]]
    A = cartan_E(r)
    data = layer_data(r, I, o, node, free, B, W)
    old, new = data[3:5]
    branch = mode(r, I, o, node)
    if branch is True or branch in ("linear", "middle1"):
        # Independently compare the homogeneous ratios on the untouched
        # plane. A constant or affine ratio forces a higher-order test.
        def lines(record):
            return Counter(tuple(S.Rational(x, next(y for y in v if y)) for x in v) for v in record[0])

        for before, after in zip(old, new):
            delta = lines(before)
            delta.subtract(lines(after))
            assert all(m >= 0 or not any(v[j] for j in free) for v, m in delta.items())
            assert sum(m for v, m in delta.items() if v[free[0]]) == int(branch is not True)
            assert all(not m or not v[free[1]] for v, m in delta.items())
    if branch in ("middle1", "middle2"):
        slots = list(range(1, len(path) + 2))
        for i in extra[0]:
            j = path.index(i)
            slots[j], slots[j + 1] = slots[j + 1], slots[j]
        assert slots[0] == 2 and slots[-2] == 1 and slots[1] == len(slots)
    if len(path) == 1 and A[node, path[0]]:
        assert all(t[1] for t in new)
    elif branch in ("middle1", "middle2"):
        assert new[-1][1]
    else:
        assert [t[1] for t in old] == [t[1] for t in new]
    return data


def mode(r, I, o, k):
    A = cartan_E(r)
    (h,) = [i for i in range(r) if A[k, i] < 0]
    pair, q, w, e = o
    if h in pair:
        return True
    assert h not in I
    linear = all(A[h, i] >= 0 or i in I for i in range(r))
    if h in q[1:-1]:
        assert h == q[1]
        return "middle1" if linear else "middle2"
    return "linear" if linear else False


WITNESSES = {
    60123: (1, 0, False, [0, 2, 15, 168, 228, 747]),
    60124: (3, 0, True, [0, 20, 22, 124, 218, 633, 751, 888, 1335]),
    60125: (0, 1, False, [0, 12, 35, 94, 215, 402]),
    60134: (2, 1, False, [1, 2, 32, 210, 397, 486]),
    60135: (0, 1, True, [0, 1, 2, 34, 111, 146, 273, 620, 751]),
    60145: (2, 0, False, [0, 1, 54, 57, 114, 226, 416, 437, 902]),
    60235: (0, 0, False, [1, 4, 8, 160, 580, 1011]),
    60245: (1, 0, False, [0, 1, 26, 72, 95, 101, 108, 264, 383]),
    60345: (1, 5, False, [4, 5, 7, 160, 550, 1011]),
    61235: (1, 1, False, [0, 1, 34, 133, 292, 469]),
    61245: (2, 5, True, [0, 14, 93, 135, 177, 280, 288, 318, 700]),
    61345: (1, 1, False, [0, 1, 65, 118, 182, 257]),
    70123: (1, 0, False, [0, 2, 4, 97, 172, 331, 638]),
    70124: (3, 0, True, [0, 1, 2, 15, 68, 117, 165, 176, 258, 282]),
    70125: (3, 0, False, [0, 1, 8, 72, 101, 160, 599, 617, 1256, 1731]),
    70126: (0, 1, False, [0, 2, 12, 230, 301, 304, 582]),
    70134: (2, 1, False, [0, 1, 4, 29, 49, 158, 353]),
    70135: (3, 1, True, [0, 4, 7, 60, 88, 123, 225, 326, 333, 581]),
    70136: (0, 1, True, [0, 1, 2, 55, 99, 353, 466, 472, 476, 569]),
    70145: (3, 0, False, [0, 7, 12, 157, 161, 218, 472]),
    70146: (2, 0, False, [0, 2, 7, 66, 104, 115, 170, 207, 1088, 1227]),
    70156: (1, 6, False, [0, 6, 9, 18, 112, 635, 697, 800, 904, 1077]),
    70236: (0, 0, False, [1, 2, 4, 60, 96, 138, 426]),
    70246: (1, 0, False, [0, 1, 2, 67, 84, 207, 440, 841, 1139, 1452]),
    70256: (1, 0, False, [0, 1, 11, 20, 104, 191, 409, 468, 519, 779]),
    70346: (1, 0, False, [1, 2, 10, 96, 218, 426, 436]),
    70356: (1, 6, True, [0, 4, 6, 43, 114, 121, 175, 267, 568, 1111]),
    70456: (1, 0, False, [0, 2, 21, 65, 105, 107, 175]),
    71236: (1, 1, False, [0, 4, 7, 16, 48, 366, 681]),
    71246: (2, 1, True, [0, 4, 5, 21, 118, 155, 182, 199, 345, 1228]),
    71256: (2, 6, False, [0, 1, 2, 12, 52, 97, 153, 215, 1195, 1197]),
    71346: (1, 1, False, [1, 2, 10, 33, 93, 382, 749]),
    71356: (2, 1, True, [1, 5, 9, 33, 237, 321, 492, 589, 686, 1229]),
    71456: (1, 1, False, [0, 2, 6, 304, 384, 563, 582]),
    80123: (1, 0, False, [2, 6, 8, 120, 141, 263, 586]),
    80124: (3, 0, True, [0, 2, 14, 43, 524, 561, 599, 656, 837, 1130]),
    80125: (3, 0, False, [2, 4, 7, 94, 446, 521, 625, 1236, 1326]),
    80126: (3, 0, False, [0, 1, 20, 108, 199, 271, 284, 479, 511, 907]),
    80127: (0, 1, False, [2, 7, 22, 24, 123, 373, 483]),
    80134: (2, 1, False, [0, 2, 8, 142, 248, 544, 760]),
    80135: (3, 1, True, [1, 12, 17, 47, 315, 507, 545, 559, 584, 994]),
    80136: (3, 1, False, [1, 4, 24, 127, 273, 448, 606, 804, 972, 1267]),
    80137: (0, 1, True, [0, 5, 7, 8, 255, 310, 318, 527, 694, 1723]),
    80145: (3, 0, False, [0, 2, 5, 15, 275, 538, 1164]),
    80146: (3, 0, True, [2, 8, 10, 327, 334, 378, 981, 1048, 1294, 1761]),
    80147: (1, 7, False, [0, 2, 5, 7, 49, 231, 312, 408, 593, 1608]),
    80156: (3, 0, False, [0, 6, 33, 131, 141, 263, 861]),
    80157: (2, 0, False, [2, 4, 13, 67, 81, 133, 174, 247, 286, 362]),
    80167: (1, 7, False, [0, 1, 4, 64, 101, 103, 293, 442, 718, 733]),
    80237: (0, 0, False, [2, 4, 10, 20, 160, 169, 280]),
    80247: (1, 0, False, [0, 1, 10, 195, 375, 519, 559, 592, 723, 1139]),
    80257: (1, 0, False, [2, 6, 9, 164, 192, 245, 355, 606, 1334, 1799]),
    80267: (1, 0, False, [1, 8, 22, 221, 294, 331, 343, 516, 818, 892]),
    80347: (1, 7, False, [0, 4, 5, 160, 252, 280, 803]),
    80357: (1, 0, True, [1, 10, 11, 35, 86, 105, 542, 1421, 1514, 2443]),
    80367: (1, 7, False, [1, 4, 11, 203, 341, 413, 419, 503, 526, 864]),
    80457: (1, 0, False, [0, 2, 4, 7, 91, 191, 530]),
    80467: (1, 0, True, [1, 8, 10, 86, 148, 324, 454, 651, 1003, 1200]),
    80567: (1, 0, False, [0, 2, 6, 51, 88, 365, 484]),
    81237: (1, 1, False, [4, 5, 8, 64, 212, 772, 1006]),
    81247: (2, 1, True, [4, 6, 9, 26, 153, 272, 614, 1090, 2352, 3509]),
    81257: (2, 1, False, [5, 9, 12, 100, 218, 271, 682, 767, 788, 1481]),
    81267: (2, 7, False, [0, 1, 9, 172, 218, 340, 414, 592, 764, 1419]),
    81347: (1, 1, False, [0, 4, 5, 53, 95, 195, 772]),
    81357: (2, 1, True, [1, 2, 12, 194, 221, 315, 357, 493, 568, 931]),
    81367: (2, 1, False, [1, 4, 11, 62, 67, 155, 199, 389, 484]),
    81457: (1, 1, False, [0, 2, 20, 123, 348, 483, 561]),
    81467: (1, 1, True, [1, 4, 11, 39, 280, 330, 487, 534, 713, 1200]),
    81567: (1, 1, False, [0, 3, 9, 161, 312, 470, 868]),
}


if __name__ == "__main__":
    assert S.isprime(p)
    for r in list(map(int, [v for v in sys.argv[1:] if not v.startswith("--")])) or [6, 7, 8]:
        for I in combinations(range(r), 4):
            if len(set(I) & {0, 1, r - 1}) < 2:
                continue
            t = int(str(r) + "".join(map(str, I)))
            j, k, special, seeds = WITNESSES[t]
            rank_test(r, I)
            o = list(candidates(r, I))[j]
            assert k in set(I) - set(o[0])
            data = four(r, I, o, k)
            if special:
                split_projector(*data[:3])
            end = mode(r, I, o, k)
            trials = range(12000) if "--discover" in sys.argv else seeds
            print(t, ":", test(data, trials, special, end), ",", sep="", flush=True)
