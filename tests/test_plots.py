"""Görselleştirme testleri (Zeynep)."""
import numpy as np

from biodizi.alignment import needleman_wunsch, smith_waterman
from biodizi.io_utils import get_scoring
from biodizi.models import AlignmentResult
from biodizi.plots import plot_matrix, render_alignment

DNA = get_scoring("DNA")


def sahte_sonuc():
    """Sözleşmeye uygun, elle yazılmış küçük bir sonuç (matris değerleri uydurma)."""
    return AlignmentResult(
        mode="global", seq1="GAT", seq2="GT",
        aligned1="GAT", aligned2="G-T",
        score=0.0, identity=200 / 3, gaps=1,
        matrix=np.zeros((4, 3)),
        path=[(0, 0), (1, 1), (2, 1), (3, 2)],
    )


def test_isi_haritasi_ve_yol_cizilir():
    sekil = plot_matrix(sahte_sonuc())
    isi, yol = sekil.data
    assert isi.type == "heatmap"
    assert np.array(isi.z).shape == (4, 3)
    assert list(yol.x) == [0, 1, 1, 2]
    assert list(yol.y) == [0, 1, 2, 3]
    assert len(sekil.layout.shapes) == 4      # küçük matriste her yol hücresi çerçeveli


def test_global_matris_sifir_ortali_renk_olcegi():
    sekil = plot_matrix(needleman_wunsch("GATTACA", "GCATGCG", DNA))
    assert sekil.data[0].zmid == 0


def test_lokal_matris_sifirdan_baslar():
    sekil = plot_matrix(smith_waterman("GATTACA", "GCATGCG", DNA))
    assert sekil.data[0].zmin == 0


def test_bos_lokal_hizalamada_yol_cizilmez():
    sekil = plot_matrix(smith_waterman("AAAA", "CCCC", DNA))
    assert len(sekil.data) == 1


def test_renkli_hizalama_isaretleri():
    html = render_alignment(sahte_sonuc())
    assert html.count("<span") >= 6
    assert "|" in html and "eşleşme" in html


def test_uzun_hizalama_satirlara_bolunur():
    sonuc = needleman_wunsch("ACGT" * 40, "ACGT" * 40, DNA)
    html = render_alignment(sonuc)
    assert "<br><br>" in html          # 160 sütun -> 3 blok
    assert " 160<br>" in html           # son konum numarası


def test_bos_lokal_hizalama_mesaji():
    assert "boş" in render_alignment(smith_waterman("AAAA", "CCCC", DNA))
