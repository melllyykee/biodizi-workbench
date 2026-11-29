"""
Veri katmanı: dizi okuma, tür tanıma, puanlama ayarları ve giriş kontrolleri.

Sorumlu: Melike

Fonksiyonların adı, aldığı ve verdiği şeyler sözleşmeyle sabittir
(docs/sozlesme.md).

Hata kuralı: Hatalı girişte anlaşılır, Türkçe bir mesajla ValueError fırlatılır.
Bu dosyadaki fonksiyonlar ekrana hiçbir şey yazmaz; mesajı arayüz gösterir.
"""
from __future__ import annotations

import re
import string
from functools import lru_cache
from io import StringIO
from pathlib import PurePath

from Bio import SeqIO
from Bio.Align import substitution_matrices

from .models import Scoring

# --- Kararlar (docs/sozlesme.md) ---------------------------------------------
ALLOWED_EXTENSIONS = (".fasta", ".fa", ".faa", ".fna", ".txt")
MAX_FILE_BYTES = 1_000_000      # 1 MB
MAX_ALIGN_LENGTH = 1000         # hizalama için en fazla harf
MAX_HEATMAP_LENGTH = 200        # ısı haritası için en fazla harf

DEFAULT_MATCH = 1.0
DEFAULT_MISMATCH = -1.0
DEFAULT_DNA_GAP = -2.0
DEFAULT_PROTEIN_MATRIX = "BLOSUM62"
DEFAULT_PROTEIN_GAP = -8.0
SUPPORTED_MATRICES = ("BLOSUM62", "PAM250")

# --- Harf kümeleri -----------------------------------------------------------
DNA_LETTERS = set("ACGTN")                              # N = bilinmeyen baz
RNA_LETTERS = set("ACGUN")
VALID_LETTERS = set(string.ascii_uppercase) | {"*"}     # '*' = proteinde durdurma kodonu

FASTA_ORNEGI = ">dizi1\nGATTACA\n>dizi2\nGCATGCG"


def _kaynaktan_metin(source) -> str:
    """Yapıştırılan metni ya da yüklenen dosyayı düz metne çevirir."""
    if hasattr(source, "getvalue"):                     # Streamlit'in yüklenen dosya nesnesi
        uzanti = PurePath(getattr(source, "name", "") or "").suffix.lower()
        if uzanti not in ALLOWED_EXTENSIONS:
            raise ValueError(
                f"Desteklenmeyen dosya türü: '{uzanti or 'uzantısız'}'. "
                f"Kabul edilenler: {', '.join(ALLOWED_EXTENSIONS)}"
            )
        source = source.getvalue()

    if isinstance(source, bytes):
        if len(source) > MAX_FILE_BYTES:
            raise ValueError(f"Dosya {MAX_FILE_BYTES // 1_000_000} MB'tan büyük. Daha küçük bir dosya yükleyin.")
        try:
            return source.decode("utf-8-sig")           # -sig: Windows'taki BOM karakterini atar
        except UnicodeDecodeError:
            raise ValueError("Dosya metin olarak okunamadı. FASTA dosyası düz metin (UTF-8) olmalı.") from None

    if isinstance(source, str):
        if len(source.encode("utf-8")) > MAX_FILE_BYTES:
            raise ValueError(f"Metin {MAX_FILE_BYTES // 1_000_000} MB'tan büyük.")
        return source

    raise ValueError("Giriş okunamadı: metin ya da dosya bekleniyordu.")


def read_sequences(source) -> list[tuple[str, str]]:
    """FASTA girdisini okur.

    source: Yapıştırılan metin (str), dosya içeriği (bytes) ya da Streamlit'in
            yüklenen dosya nesnesi (.name ve .getvalue() özellikleri olan nesne).

    Döndürür: [(ad, dizi), ...] listesi. Diziler büyük harfli, boşluksuz düz metindir.

    ValueError fırlatır:
      - dosya uzantısı ALLOWED_EXTENSIONS içinde değilse
      - dosya MAX_FILE_BYTES'tan büyükse
      - içerik boşsa ya da FASTA formatında değilse ('>' başlık satırı yoksa)
      - bir kayıtta dizi yoksa ya da dizide geçersiz karakter varsa
      - bir dizi MAX_ALIGN_LENGTH'ten uzunsa
      - 2'den az dizi varsa
    """
    metin = _kaynaktan_metin(source).strip()
    if not metin:
        raise ValueError("Giriş boş. En az iki dizi içeren bir FASTA metni girin.")
    if not metin.startswith(">"):
        raise ValueError(
            "Giriş FASTA formatında değil. Her dizi '>' ile başlayan bir başlık satırıyla "
            f"başlamalı, örneğin:\n\n{FASTA_ORNEGI}"
        )

    diziler: list[tuple[str, str]] = []
    for kayit in SeqIO.parse(StringIO(metin), "fasta"):
        ad = kayit.description.strip() or kayit.id or f"dizi{len(diziler) + 1}"
        dizi = re.sub(r"\s+", "", str(kayit.seq)).upper()

        if not dizi:
            raise ValueError(f"'{ad}' başlıklı kayıtta dizi yok.")
        gecersiz = sorted(set(dizi) - VALID_LETTERS)
        if gecersiz:
            raise ValueError(
                f"'{ad}' dizisinde geçersiz karakter var: {' '.join(gecersiz)}. "
                "Yalnızca harfler (proteinde ayrıca '*') kullanılabilir."
            )
        if len(dizi) > MAX_ALIGN_LENGTH:
            raise ValueError(
                f"'{ad}' dizisi {len(dizi)} harf. En fazla {MAX_ALIGN_LENGTH} harflik diziler hizalanabilir."
            )
        diziler.append((ad, dizi))

    if len(diziler) < 2:
        raise ValueError(f"En az iki dizi gerekli, girişte {len(diziler)} dizi var.")
    return diziler


def detect_type(seq: str) -> str:
    """Dizinin türünü bulur: "DNA", "RNA" veya "protein".

    Yalnızca A, C, G, T, N harflerinden oluşan dizi DNA; T yerine U varsa RNA;
    başka harf içeren her dizi protein kabul edilir.
    """
    harfler = set(seq.upper())
    if not harfler:
        raise ValueError("Boş dizinin türü belirlenemez.")
    if harfler <= DNA_LETTERS:
        return "DNA"
    if harfler <= RNA_LETTERS:
        return "RNA"
    if harfler <= DNA_LETTERS | RNA_LETTERS:
        raise ValueError("Dizide hem T hem U var; DNA mı RNA mı olduğu anlaşılamadı.")
    return "protein"


@lru_cache(maxsize=None)
def _matris_yukle(ad: str):
    """Biopython'dan skor matrisini yükler (her matris bir kez okunur)."""
    return substitution_matrices.load(ad)


def get_scoring(
    seq_type: str,
    matrix_name: str | None = None,
    match: float = DEFAULT_MATCH,
    mismatch: float = DEFAULT_MISMATCH,
    gap: float | None = None,
) -> Scoring:
    """Kullanıcının ayarlarından Scoring paketi üretir.

    DNA/RNA: match, mismatch ve gap kullanılır, matrix None olur.
    protein: matrix_name (BLOSUM62 ya da PAM250) Biopython ile yüklenir,
             gap verilmezse DEFAULT_PROTEIN_GAP kullanılır.
    """
    if seq_type not in ("DNA", "RNA", "protein"):
        raise ValueError(f"Bilinmeyen dizi türü: {seq_type}")
    if gap is None:
        gap = DEFAULT_PROTEIN_GAP if seq_type == "protein" else DEFAULT_DNA_GAP
    if gap > 0:
        raise ValueError("Boşluk (gap) cezası sıfır ya da negatif olmalı, örneğin -2.")

    if seq_type == "protein":
        ad = matrix_name or DEFAULT_PROTEIN_MATRIX
        if ad not in SUPPORTED_MATRICES:
            raise ValueError(f"Desteklenmeyen matris: {ad}. Seçenekler: {', '.join(SUPPORTED_MATRICES)}")
        return Scoring("protein", float(match), float(mismatch), float(gap), _matris_yukle(ad))

    if match <= 0:
        raise ValueError("Eşleşme puanı pozitif olmalı, örneğin +1.")
    if mismatch >= match:
        raise ValueError("Uyuşmazlık puanı eşleşme puanından küçük olmalı.")
    return Scoring(seq_type, float(match), float(mismatch), float(gap), None)


def check_pair(seq1: str, seq2: str, scoring: Scoring) -> None:
    """Hizalamadan hemen önceki son kontrol. Sorun yoksa hiçbir şey döndürmez.

    ValueError fırlatır:
      - iki dizinin türü farklıysa ya da puanlamanın türüyle uyuşmuyorsa
      - protein harflerinden biri seçilen matriste yoksa
    """
    tur1, tur2 = detect_type(seq1), detect_type(seq2)
    if tur1 != tur2:
        raise ValueError(f"Diziler farklı türde: 1. dizi {tur1}, 2. dizi {tur2}. Aynı türde iki dizi seçin.")
    if tur1 != scoring.seq_type:
        raise ValueError(f"Puanlama {scoring.seq_type} için ayarlanmış ama diziler {tur1}.")
    if scoring.matrix is not None:
        eksik = sorted(set(seq1 + seq2) - set(scoring.matrix.alphabet))
        if eksik:
            raise ValueError(
                f"Şu harfler seçilen skor matrisinde yok: {' '.join(eksik)}. "
                "Bu harfleri çıkarın ya da bilinmeyen amino asit için 'X' kullanın."
            )
