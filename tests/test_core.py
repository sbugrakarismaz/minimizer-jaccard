"""Vektörel kodu, yavaş ama açık saf Python karşılıklarıyla karşılaştırır."""
import unittest

import numpy as np

from src import kmers
from src.jaccard import jaccard, minhash_jaccard, spearman
from src.minimizer import minimizer_positions
from src.minmer import matching_window, minmer_positions
from src.mutate import mutate
from src.schemes import Params, sketch
from src.strobemer import randstrobes, strobe_lengths
from src.syncmer import syncmer_positions

RNG = np.random.default_rng(7)
COMP = str.maketrans("ACGT", "TGCA")


def random_seq(n):
    return "".join(RNG.choice(list("ACGT"), n))


def revcomp(s):
    return s.translate(COMP)[::-1]


def code(s):
    v = 0
    for c in s:
        v = v * 4 + "ACGT".index(c)
    return v


class Kmers(unittest.TestCase):
    def test_canonical_matches_strings(self):
        seq = random_seq(120)
        for k in (1, 2, 5, 15, 21, 31, 32):
            want = [min(code(seq[i:i + k]), code(revcomp(seq[i:i + k]))) for i in range(len(seq) - k + 1)]
            self.assertEqual(kmers.canonical_kmers(kmers.encode(seq), k).tolist(), want)

    def test_segments_skip_n(self):
        segs = kmers.segments(kmers.encode("NNACGTNacNGGG"), 3)
        self.assertEqual([kmers.decode(s) for s in segs], ["ACGT", "GGG"])

    def test_sliding(self):
        x = RNG.integers(0, 50, 80)
        for w in (1, 2, 3, 7, 8, 13, 80):
            want = [x[i:i + w].min() for i in range(len(x) - w + 1)]
            self.assertEqual(kmers.sliding(np.minimum, x, w).tolist(), want)

    def test_unique(self):
        x = RNG.integers(0, 40, 200, dtype=np.uint64)
        np.testing.assert_array_equal(kmers.unique(x), np.unique(x))

    def test_splitmix_reference(self):
        """splitmix64'ün bilinen ilk iki çıktısı (durum 0)."""
        z = np.zeros(1, dtype=np.uint64)
        self.assertEqual(int(kmers.hash64(z, 0)[0]), 0xE220A8397B1DCDAF)
        self.assertEqual(int(kmers.hash64(z, 1)[0]), 0x6E789E6AA1B965F4)


class Schemes(unittest.TestCase):
    def test_minimizer_bruteforce(self):
        for order in (RNG.integers(0, 6, 60), RNG.random(60)):
            for w in (1, 4, 11, 60, 99):
                W = min(w, 60)
                want = {min(range(a, a + W), key=lambda j: (order[j], j)) for a in range(60 - W + 1)}
                self.assertEqual(set(minimizer_positions(order, w).tolist()), want)

    def test_minmer_bruteforce(self):
        for order in (RNG.integers(0, 6, 60), RNG.random(60)):
            for w, s in ((5, 1), (9, 3), (20, 7), (60, 4), (4, 4), (99, 2)):
                W, want = min(w, 60), set()
                for a in range(60 - W + 1):
                    want |= set(sorted(range(a, a + W), key=lambda j: (order[j], j))[:s])
                self.assertEqual(set(minmer_positions(order, w, s).tolist()), want)

    def test_minmer_s1_is_minimizer(self):
        order = RNG.integers(0, 1000, 5000)
        np.testing.assert_array_equal(minmer_positions(order, 10, 1), minimizer_positions(order, 10))

    def test_syncmer_bruteforce(self):
        order = RNG.integers(0, 9, 70)
        k, s = 9, 4
        want = [i for i in range(70 - (k - s)) if min(order[i:i + k - s + 1]) in (order[i], order[i + k - s])]
        self.assertEqual(syncmer_positions(order, k, s).tolist(), want)

    def test_strobemer_bruteforce(self):
        codes, k, gap = kmers.encode(random_seq(150)), 11, 8
        l1, l2 = strobe_lengths(k)
        h1 = kmers.hash64(kmers.forward_kmers(codes, l1), 3)
        h2 = kmers.hash64(kmers.forward_kmers(codes, l2), 4)
        _, pos2 = randstrobes(codes, k, gap, seed=3)
        self.assertEqual(len(pos2), 150 - l1 - gap + 1 - l2 + 1)
        for i, p in enumerate(pos2):
            self.assertEqual(p, min(range(i + l1, i + l1 + gap), key=lambda j: int(h1[i] ^ h2[j])))

    def test_densities_match(self):
        codes = RNG.integers(0, 4, 300_000, dtype=np.uint8)
        for k, w in ((15, 5), (21, 10), (31, 20)):
            _, dens = sketch(codes, Params(k, w), seed=1)
            for name, d in dens.items():
                self.assertAlmostEqual(d / (2 / (w + 1)), 1, delta=0.03, msg=f"{name} k={k} w={w}")

    def test_strand_symmetry(self):
        seq = random_seq(5000)
        a, _ = sketch(kmers.encode(seq), Params(21, 10), seed=2)
        b, _ = sketch(kmers.encode(revcomp(seq)), Params(21, 10), seed=2)
        for name in a:
            np.testing.assert_array_equal(a[name], b[name])

    def test_matching_window_s1(self):
        self.assertEqual(matching_window(2 / 11, 1), 10)


class JaccardAndMutation(unittest.TestCase):
    def test_jaccard(self):
        a, b = np.array([1, 2, 3]), np.array([2, 3, 4, 5])
        self.assertEqual(jaccard(a, b), 2 / 5)
        self.assertEqual(minhash_jaccard(a, b, 2), 1 / 2)

    def test_spearman(self):
        self.assertAlmostEqual(spearman([1, 2, 3, 4], [1, 4, 9, 16]), 1)
        self.assertAlmostEqual(spearman([1, 2, 3], [3, 2, 1]), -1)
        self.assertAlmostEqual(spearman([1, 2, 2, 4], [1, 3, 2, 4]), 0.9486832980505138)

    def test_substitution_rate(self):
        x = RNG.integers(0, 4, 200_000, dtype=np.uint8)
        y = mutate(x, 0.05, np.random.default_rng(1))
        self.assertEqual(len(x), len(y))
        self.assertAlmostEqual((x != y).mean(), 0.05, delta=0.003)

    def test_indels(self):
        x = RNG.integers(0, 4, 200_000, dtype=np.uint8)
        self.assertTrue((mutate(x, 0.0, np.random.default_rng(1), 0.5) == x).all())
        y = mutate(x, 0.05, np.random.default_rng(1), 0.5)
        self.assertNotEqual(len(x), len(y))
        self.assertLess(y.max(), 4)
        self.assertAlmostEqual(len(y) / len(x), 1, delta=0.01)


if __name__ == "__main__":
    unittest.main()
