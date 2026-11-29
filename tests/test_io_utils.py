"""Veri katmanı testleri (Melike)."""
from pathlib import Path

import pytest

from biodizi import io_utils
from biodizi.io_utils import check_pair, detect_type, get_scoring, read_sequences

ORNEKLER = Path(__file__).parent.parent / "data" / "examples"


def oku(dosya_adi: str) -> str:
    return (ORNEKLER / dosya_adi).read_text(encoding="utf-8")


class YuklenenDosya:
    """Streamlit'in yüklenen dosya nesnesini taklit eder (testler için)."""

    def __init__(self, name: str, veri: bytes):
        self.name = name
        self._veri = veri

    def getvalue(self) -> bytes:
        return self._veri


# --- read_sequences: doğru girişler ------------------------------------------

def test_dna_ornegi_iki_dizi_okur():
    diziler = read_sequences(oku("dna_ornek.fasta"))
    assert [dizi for _, dizi in diziler] == ["GATTACA", "GCATGCG"]
    assert diziler[0][0] == "dizi1 ders ornegi"


def test_protein_ornegi_okur():
    diziler = read_sequences(oku("protein_ornek.fasta"))
    assert [dizi for _, dizi in diziler] == ["HEAGAWGHEE", "PAWHEAE"]


def test_coklu_dizi_okur():
    assert len(read_sequences(oku("coklu_dna.fasta"))) == 3


def test_kucuk_harf_ve_cok_satirli_dizi():
    diziler = read_sequences(">a\ngatt\naca\n>b\nGC ATG\n")
    assert [dizi for _, dizi in diziler] == ["GATTACA", "GCATG"]


def test_yuklenen_dosya_ve_bom():
    dosya = YuklenenDosya("ornek.fasta", "﻿>a\nACGT\n>b\nACGA\n".encode("utf-8"))
    assert len(read_sequences(dosya)) == 2


# --- read_sequences: hatalı girişler -----------------------------------------

@pytest.mark.parametrize("dosya_adi", [
    "hatali_tek_dizi.fasta",
    "hatali_gecersiz_harf.fasta",
    "hatali_format.txt",
    "hatali_bos.fasta",
])
def test_hatali_ornek_dosyalar_hata_verir(dosya_adi):
    with pytest.raises(ValueError):
        read_sequences(oku(dosya_adi))


def test_gecersiz_karakter_mesajda_yazar():
    with pytest.raises(ValueError, match="#"):
        read_sequences(oku("hatali_gecersiz_harf.fasta"))


def test_basliksiz_metin_ornek_gosterir():
    with pytest.raises(ValueError, match="FASTA formatında değil"):
        read_sequences("GATTACA")


def test_bos_kayit_hata_verir():
    with pytest.raises(ValueError, match="dizi yok"):
        read_sequences(">a\n>b\nACGT\n")


def test_cok_uzun_dizi_hata_verir():
    uzun = "A" * (io_utils.MAX_ALIGN_LENGTH + 1)
    with pytest.raises(ValueError, match="en fazla|En fazla"):
        read_sequences(f">a\n{uzun}\n>b\nACGT\n")


def test_yanlis_uzanti_hata_verir():
    with pytest.raises(ValueError, match="Desteklenmeyen dosya türü"):
        read_sequences(YuklenenDosya("resim.png", b">a\nACGT\n>b\nACGT\n"))


def test_buyuk_dosya_hata_verir():
    veri = b">a\n" + b"A" * (io_utils.MAX_FILE_BYTES + 1)
    with pytest.raises(ValueError, match="MB"):
        read_sequences(YuklenenDosya("buyuk.fasta", veri))


def test_metin_olmayan_dosya_hata_verir():
    with pytest.raises(ValueError, match="UTF-8"):
        read_sequences(YuklenenDosya("bozuk.fasta", b"\xff\xfe\x00\x81"))


# --- detect_type ---------------------------------------------------------------

@pytest.mark.parametrize("dizi, beklenen", [
    ("GATTACA", "DNA"),
    ("ACGTN", "DNA"),
    ("GAUUACA", "RNA"),
    ("HEAGAWGHEE", "protein"),
    ("acgt", "DNA"),
])
def test_tur_tanima(dizi, beklenen):
    assert detect_type(dizi) == beklenen


def test_hem_t_hem_u_hata_verir():
    with pytest.raises(ValueError, match="hem T hem U"):
        detect_type("ACGTU")


# --- get_scoring ---------------------------------------------------------------

def test_dna_varsayilan_puanlar():
    puanlama = get_scoring("DNA")
    assert (puanlama.match, puanlama.mismatch, puanlama.gap) == (1.0, -1.0, -2.0)
    assert puanlama.matrix is None


def test_protein_varsayilan_blosum62():
    puanlama = get_scoring("protein")
    assert puanlama.gap == -8.0
    assert puanlama.pair("W", "W") == 11


def test_pam250_yuklenir():
    assert get_scoring("protein", "PAM250").matrix is not None


@pytest.mark.parametrize("ayar, mesaj", [
    ({"seq_type": "DNA", "gap": 2}, "Boşluk"),
    ({"seq_type": "DNA", "match": 0}, "Eşleşme"),
    ({"seq_type": "DNA", "match": 1, "mismatch": 1}, "Uyuşmazlık"),
    ({"seq_type": "protein", "matrix_name": "BLOSUM45"}, "Desteklenmeyen matris"),
    ({"seq_type": "lipid"}, "Bilinmeyen"),
])
def test_hatali_puanlama_ayarlari(ayar, mesaj):
    with pytest.raises(ValueError, match=mesaj):
        get_scoring(**ayar)


# --- check_pair ----------------------------------------------------------------

def test_uygun_cift_hata_vermez():
    check_pair("GATTACA", "GCATGCG", get_scoring("DNA"))
    check_pair("HEAGAWGHEE", "PAWHEAE", get_scoring("protein"))


def test_farkli_turler_hata_verir():
    with pytest.raises(ValueError, match="farklı türde"):
        check_pair("GATTACA", "HEAGAWGHEE", get_scoring("DNA"))


def test_matriste_olmayan_harf_hata_verir():
    with pytest.raises(ValueError, match="J"):
        check_pair("HEAGJW", "PAWHEAE", get_scoring("protein"))
