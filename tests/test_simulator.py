"""Sunumdaki / index.html simülatöründeki küçük örnekler aynı sonucu vermeli."""
import unittest

from src.kmers import encode, forward_kmers, sim_hash
from src.minimizer import minimizer_positions
from src.syncmer import syncmer_positions

TRAP = "AAACAGATAAACAGATAAAC"
C1 = "CTATTGCTGTGTCCAG"
C2 = C1[:7] + "A" + C1[8:]  # simülatördeki "Mutasyonu uygula: T -> A", 8. baz


def kmer_strings(seq, k, pos):
    return [seq[i:i + k] for i in pos]


def minis(seq, k, w, order="lex"):
    v = forward_kmers(encode(seq), k)
    return minimizer_positions({"lex": v, "m13": v % 13, "hash": sim_hash(v, k)}[order], w)


def syncs(seq, k, s):
    return syncmer_positions(forward_kmers(encode(seq), s), k, s)


class SimulatorExamples(unittest.TestCase):
    def test_trap_sequence(self):
        self.assertEqual(len(TRAP) - 3 + 1, 18)
        self.assertEqual(len(minis(TRAP, 3, 6)), 7)
        self.assertEqual(len(minis(TRAP, 3, 6, "hash")), 3)

    def test_scenario_c(self):
        self.assertEqual(len(C1) - 4 + 1, 13)
        self.assertEqual((len(minis(C1, 4, 6)), len(minis(C2, 4, 6))), (3, 2))
        self.assertEqual((len(syncs(C1, 4, 2)), len(syncs(C2, 4, 2))), (9, 10))

    def test_scenario_c_context(self):
        """Mutasyona dokunmayan k-mer'lerde syncmer seçimi değişmez, minimizer değişebilir."""
        far = [j for j in range(13) if not j <= 7 < j + 4]
        changed = lambda a, b: [j for j in far if (j in a) != (j in b)]
        self.assertEqual(changed(set(syncs(C1, 4, 2)), set(syncs(C2, 4, 2))), [])
        self.assertTrue(changed(set(minis(C1, 4, 6)), set(minis(C2, 4, 6))))

    def test_paper_figures(self):
        """Makale Şekil 2 (alfabetik; düzeltilmiş hâli {ACT, ACC}) ve Şekil 3 (mod 13)."""
        seq = "GACTATACCTT"
        self.assertEqual(set(kmer_strings(seq, 3, minis(seq, 3, 6))), {"ACT", "ACC"})
        self.assertEqual(set(kmer_strings(seq, 3, minis(seq, 3, 6, "m13"))), {"CTA", "ACC"})


if __name__ == "__main__":
    unittest.main()
