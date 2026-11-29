"""
Ortak veri paketleri (arayüz sözleşmesi).

Bu dosyadaki iki sınıf, üç modülün birbiriyle konuştuğu tek yerdir.
Bir alan eklenecek ya da değişecekse önce WhatsApp grubunda konuşulur,
sonra docs/sozlesme.md ile birlikte güncellenir.

Sorumlu: Melike
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Scoring:
    """Puanlama ayarları. io_utils.get_scoring() üretir, hizalama fonksiyonları kullanır."""

    seq_type: str           # "DNA", "RNA" veya "protein"
    match: float            # DNA/RNA için eşleşme puanı (ör. +1)
    mismatch: float         # DNA/RNA için uyuşmazlık puanı (ör. -1)
    gap: float              # boşluk cezası, negatif sayı (ör. -2), doğrusal
    matrix: object | None   # protein için BLOSUM62/PAM250, DNA/RNA'da None

    def pair(self, a: str, b: str) -> float:
        """İki harfin hizalanma puanı.

        Hizalama algoritmaları dizinin türüyle ilgilenmez;
        yalnızca bu fonksiyonu ve `gap` değerini kullanır.
        """
        if self.matrix is not None:
            return float(self.matrix[a, b])
        return self.match if a == b else self.mismatch


@dataclass
class AlignmentResult:
    """Hizalama sonucu. alignment.py üretir, plots.py çizer."""

    mode: str                       # "global" veya "local"
    seq1: str                       # orijinal 1. dizi
    seq2: str                       # orijinal 2. dizi
    aligned1: str                   # boşluklu ("-") hizalanmış 1. dizi
    aligned2: str                   # boşluklu ("-") hizalanmış 2. dizi
    score: float                    # hizalama skoru
    identity: float                 # % özdeşlik (0-100): eşleşen sütun / hizalama uzunluğu
    gaps: int                       # hizalamadaki toplam "-" sayısı
    matrix: np.ndarray              # DP matrisi: (len(seq1)+1) x (len(seq2)+1)
    path: list[tuple[int, int]]     # traceback yolu: (satır, sütun) hücreleri, baştan sona
