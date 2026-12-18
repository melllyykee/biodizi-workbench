"""
BioDizi-Workbench: Streamlit ana sayfası.

Sorumlu: Zeynep
Çalıştırmak için:  streamlit run app.py

Sayfanın akışı (sözleşme, docs/sozlesme.md):
  1. Kullanıcı örnek veri seçer, dosya yükler ya da metin yapıştırır
     -> io_utils.read_sequences(source)          (Melike)
  2. 2'den fazla dizi varsa kullanıcı hangi ikisini hizalayacağını seçer
  3. Dizi türü bulunur ve gösterilir
     -> io_utils.detect_type(seq)                 (Melike)
  4. Kenar çubuğundaki ayarlardan puanlama paketi üretilir
     -> io_utils.get_scoring(...)                 (Melike)
     -> io_utils.check_pair(seq1, seq2, scoring)  (Melike)
  5. Hizalama yapılır
     -> alignment.needleman_wunsch / smith_waterman  (Ayşe)
  6. Sonuç gösterilir
     -> plots.render_alignment(result), plots.plot_matrix(result)  (Zeynep)

Her adımdaki ValueError yakalanır ve kırmızı kutuda gösterilir.
"""
from pathlib import Path

import pandas as pd
import streamlit as st

from biodizi import io_utils
from biodizi.alignment import needleman_wunsch, smith_waterman
from biodizi.models import AlignmentResult
from biodizi.plots import plot_matrix, render_alignment

ORNEK_KLASORU = Path(__file__).parent / "data" / "examples"
ORNEKLER = {
    "DNA ders örneği (GATTACA / GCATGCG)": "dna_ornek.fasta",
    "Protein ders örneği (HEAGAWGHEE / PAWHEAE)": "protein_ornek.fasta",
    "Üç DNA dizisi": "coklu_dna.fasta",
    "Uzun DNA çifti (120 / 114 harf)": "uzun_dna.fasta",
}
YONTEMLER = {
    "Global (Needleman-Wunsch)": "global",
    "Lokal (Smith-Waterman)": "local",
}


# --- Yardımcı fonksiyonlar ----------------------------------------------------

def hata_goster(hata: Exception) -> None:
    """Hata mesajını kırmızı kutuda gösterir; mesajda örnek varsa onu kod kutusunda gösterir."""
    mesaj, _, ornek = str(hata).partition("\n\n")
    st.error(mesaj)
    if ornek:
        st.code(ornek, language=None)


@st.cache_data(show_spinner=False)
def hizala(seq1: str, seq2: str, yontem: str, seq_type: str, matrix_name, match: float,
           mismatch: float, gap: float) -> AlignmentResult:
    """Puanlamayı kurup hizalamayı çalıştırır. Aynı ayarlar için sonucu önbellekten verir."""
    scoring = io_utils.get_scoring(seq_type, matrix_name, match, mismatch, gap)
    fonksiyon = needleman_wunsch if yontem == "global" else smith_waterman
    return fonksiyon(seq1, seq2, scoring)


def hizalama_metni(sonuc: AlignmentResult, ad1: str, ad2: str, yontem_adi: str) -> str:
    """İndirilecek düz metin hizalama dosyası."""
    isaret = "".join(
        " " if "-" in (a, b) else ("|" if a == b else ".")
        for a, b in zip(sonuc.aligned1, sonuc.aligned2)
    )
    satirlar = [
        "# BioDizi-Workbench",
        f"# Yöntem: {yontem_adi}",
        f"# 1. dizi: {ad1}",
        f"# 2. dizi: {ad2}",
        f"# Skor: {sonuc.score:g}",
        f"# Özdeşlik: %{sonuc.identity:.1f}",
        f"# Boşluk: {sonuc.gaps}",
        "",
    ]
    for bas in range(0, len(sonuc.aligned1), 60):
        satirlar += [
            sonuc.aligned1[bas:bas + 60],
            isaret[bas:bas + 60],
            sonuc.aligned2[bas:bas + 60],
            "",
        ]
    return "\n".join(satirlar)


def matris_csv(sonuc: AlignmentResult) -> str:
    """İndirilecek DP matrisi (satırlar 1. dizi, sütunlar 2. dizi)."""
    tablo = pd.DataFrame(
        sonuc.matrix,
        index=["-"] + list(sonuc.seq1),
        columns=["-"] + list(sonuc.seq2),
    )
    return tablo.to_csv()


# --- Sayfa --------------------------------------------------------------------

st.set_page_config(page_title="BioDizi-Workbench", layout="wide")
st.title("BioDizi-Workbench")
st.caption(
    "İki dizinin global ve lokal hizalamasını dinamik programlama matrisiyle adım adım gösterir."
)

with st.sidebar:
    st.header("Ayarlar")
    yontem_adi = st.radio("Hizalama türü", list(YONTEMLER), key="yontem")
yontem = YONTEMLER[yontem_adi]

# 1. Giriş
st.subheader("1. Diziler")
giris = st.radio(
    "Giriş yöntemi", ["Örnek veri", "Dosya yükle", "Metin yapıştır"],
    horizontal=True, key="giris",
)
kaynak = None
if giris == "Örnek veri":
    ornek = st.selectbox("Örnek", list(ORNEKLER), key="ornek")
    kaynak = (ORNEK_KLASORU / ORNEKLER[ornek]).read_text(encoding="utf-8")
elif giris == "Dosya yükle":
    kaynak = st.file_uploader(
        "FASTA dosyası",
        type=[uzanti.lstrip(".") for uzanti in io_utils.ALLOWED_EXTENSIONS],
        key="dosya",
    )
else:
    metin = st.text_area("FASTA metni", height=160, placeholder=io_utils.FASTA_ORNEGI, key="metin")
    kaynak = metin if metin.strip() else None

if kaynak is None:
    st.info("Başlamak için bir FASTA dosyası yükleyin ya da metin yapıştırın.")
    st.stop()

try:
    diziler = io_utils.read_sequences(kaynak)
except ValueError as hata:
    hata_goster(hata)
    st.stop()

# 2'den fazla dizi varsa hangi ikisinin hizalanacağını kullanıcı seçer
etiketler = [f"{k + 1}. {ad} ({len(dizi)} harf)" for k, (ad, dizi) in enumerate(diziler)]
if len(diziler) > 2:
    sol, sag = st.columns(2)
    k1 = sol.selectbox("1. dizi", range(len(diziler)), index=0,
                       format_func=lambda k: etiketler[k], key="secim1")
    k2 = sag.selectbox("2. dizi", range(len(diziler)), index=1,
                       format_func=lambda k: etiketler[k], key="secim2")
    if k1 == k2:
        st.warning("İki farklı dizi seçin.")
        st.stop()
else:
    k1, k2 = 0, 1
(ad1, seq1), (ad2, seq2) = diziler[k1], diziler[k2]

try:
    tur1, tur2 = io_utils.detect_type(seq1), io_utils.detect_type(seq2)
except ValueError as hata:
    hata_goster(hata)
    st.stop()

st.caption(f"1\\. dizi: {ad1} · {len(seq1)} harf · {tur1}  \n2\\. dizi: {ad2} · {len(seq2)} harf · {tur2}")

# Puanlama ayarları dizi türüne göre değişir
with st.sidebar:
    st.subheader("Puanlama")
    st.caption(f"Dizi türü: {tur1}")
    if tur1 == "protein":
        matris_adi = st.selectbox("Skor matrisi", io_utils.SUPPORTED_MATRICES, key="matris")
        gap = st.number_input("Boşluk (gap) cezası", value=io_utils.DEFAULT_PROTEIN_GAP,
                              step=1.0, max_value=0.0, key="gap_protein")
        match, mismatch = io_utils.DEFAULT_MATCH, io_utils.DEFAULT_MISMATCH
    else:
        matris_adi = None
        match = st.number_input("Eşleşme puanı", value=io_utils.DEFAULT_MATCH, step=1.0, key="match")
        mismatch = st.number_input("Uyuşmazlık puanı", value=io_utils.DEFAULT_MISMATCH,
                                   step=1.0, key="mismatch")
        gap = st.number_input("Boşluk (gap) cezası", value=io_utils.DEFAULT_DNA_GAP,
                              step=1.0, max_value=0.0, key="gap_dna")

try:
    scoring = io_utils.get_scoring(tur1, matris_adi, match, mismatch, gap)
    io_utils.check_pair(seq1, seq2, scoring)
except ValueError as hata:
    hata_goster(hata)
    st.stop()

with st.spinner("Hizalanıyor..."):
    sonuc = hizala(seq1, seq2, yontem, tur1, matris_adi, match, mismatch, gap)

# 2. Sonuç
st.subheader("2. Hizalama")
skor, ozdeslik, bosluk, uzunluk = st.columns(4)
skor.metric("Skor", f"{sonuc.score:g}")
ozdeslik.metric("Özdeşlik", f"%{sonuc.identity:.1f}")
bosluk.metric("Boşluk", sonuc.gaps)
uzunluk.metric("Hizalama uzunluğu", len(sonuc.aligned1))
st.markdown(render_alignment(sonuc), unsafe_allow_html=True)

# 3. Matris
st.subheader("3. Dinamik programlama matrisi")
if max(len(seq1), len(seq2)) <= io_utils.MAX_HEATMAP_LENGTH:
    st.plotly_chart(plot_matrix(sonuc), width="content")
    st.caption(
        "Her hücrenin rengi skorunu gösterir. Siyah çerçeveli hücreler (uzun dizilerde siyah "
        "çizgi) traceback yolunu gösterir. "
        "Hücrenin üstüne gelince harfleri ve skoru görebilirsiniz."
    )
else:
    st.info(
        f"Diziler {io_utils.MAX_HEATMAP_LENGTH} harften uzun olduğu için matris çizilmedi. "
        "Matrisi CSV olarak indirebilirsiniz."
    )

# 4. İndirme
st.subheader("4. İndir")
indir1, indir2 = st.columns(2)
indir1.download_button(
    "Hizalamayı indir (.txt)",
    hizalama_metni(sonuc, ad1, ad2, yontem_adi),
    file_name="hizalama.txt", mime="text/plain",
)
indir2.download_button(
    "Matrisi indir (.csv)", matris_csv(sonuc),
    file_name="dp_matrisi.csv", mime="text/csv",
)

with st.expander("Nasıl çalışır?"):
    st.markdown(
        "**Global hizalama (Needleman-Wunsch)** iki diziyi baştan sona hizalar. "
        "Matrisin her hücresi, o noktaya kadarki en iyi hizalamanın skorudur ve üç yoldan "
        "birinden gelir: çapraz (iki harf hizalandı), yukarı ya da sol (bir boşluk eklendi). "
        "Skor sağ alt köşededir; geri izleme oradan sol üst köşeye gider.\n\n"
        "**Lokal hizalama (Smith-Waterman)** iki dizinin en benzer parçasını bulur. "
        "Hücre değerleri 0'ın altına düşmez; 0, hizalamanın orada yeniden başlayabileceği "
        "anlamına gelir. Skor matristeki en büyük değerdir; geri izleme 0'a ulaşınca durur.\n\n"
        "Eşit skorlarda öncelik sırası çapraz, yukarı, soldur."
    )
