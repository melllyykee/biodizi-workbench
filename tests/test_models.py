"""Ortak paketlerin testleri (Melike)."""
import numpy as np
from Bio.Align import substitution_matrices

from biodizi.models import AlignmentResult, Scoring


def dna_puanlama():
    return Scoring(seq_type="DNA", match=1, mismatch=-1, gap=-2, matrix=None)


def test_dna_eslesme_puani():
    assert dna_puanlama().pair("A", "A") == 1


def test_dna_uyusmazlik_puani():
    assert dna_puanlama().pair("A", "G") == -1


def test_protein_blosum62_puani():
    matris = substitution_matrices.load("BLOSUM62")
    puanlama = Scoring(seq_type="protein", match=0, mismatch=0, gap=-8, matrix=matris)
    assert puanlama.pair("W", "W") == 11
    assert puanlama.pair("A", "R") == puanlama.pair("R", "A")  # matris simetrik


def test_alignment_result_olusturulabilir():
    sonuc = AlignmentResult(
        mode="global", seq1="GAT", seq2="GT",
        aligned1="GAT", aligned2="G-T",
        score=0.0, identity=200 / 3, gaps=1,
        matrix=np.zeros((4, 3)),
        path=[(0, 0), (1, 1), (2, 1), (3, 2)],
    )
    assert sonuc.matrix.shape == (len(sonuc.seq1) + 1, len(sonuc.seq2) + 1)
