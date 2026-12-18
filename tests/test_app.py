"""Arayüzün uçtan uca testleri (Zeynep). Streamlit'in AppTest aracıyla sayfa tarayıcısız çalıştırılır."""
from streamlit.testing.v1 import AppTest


def uygulama():
    return AppTest.from_file("../app.py", default_timeout=30)


def metrik(at, ad):
    return next(m.value for m in at.metric if m.label == ad)


def test_acilista_ornek_dna_hizalanir():
    at = uygulama().run()
    assert not at.exception
    assert not at.error
    assert metrik(at, "Skor") != ""


def test_protein_ornegi_ve_lokal_hizalama():
    at = uygulama().run()
    at.selectbox(key="ornek").set_value("Protein ders örneği (HEAGAWGHEE / PAWHEAE)").run()
    at.radio(key="yontem").set_value("Lokal (Smith-Waterman)").run()
    assert not at.exception
    assert not at.error
    assert at.selectbox(key="matris").value == "BLOSUM62"


def test_uc_dizide_secim_kutulari_cikar():
    at = uygulama().run()
    at.selectbox(key="ornek").set_value("Üç DNA dizisi").run()
    assert not at.exception
    assert at.selectbox(key="secim1").value == 0
    assert at.selectbox(key="secim2").value == 1


def test_hatali_metin_hata_mesaji_gosterir():
    at = uygulama().run()
    at.radio(key="giris").set_value("Metin yapıştır").run()
    at.text_area(key="metin").input("GATTACA").run()
    assert not at.exception
    assert "FASTA formatında değil" in at.error[0].value


def test_sifir_eslesme_puani_reddedilir():
    at = uygulama().run()
    at.number_input(key="match").set_value(0.0).run()
    assert "Eşleşme puanı pozitif" in at.error[0].value
