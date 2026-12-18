"""
Görselleştirme: DP matrisinin ısı haritası ve renkli hizalama.

Sorumlu: Zeynep

Fonksiyonların adı, aldığı ve verdiği şeyler sözleşmeyle sabittir
(docs/sozlesme.md).

Renk kararları:
  - Lokal hizalamada matris 0 ve üstüdür: tek renkli (mavi) açıktan koyuya ölçek.
  - Global hizalamada matriste negatif değerler de vardır: iki yönlü ölçek,
    negatif = kırmızı, 0 = gri, pozitif = mavi.
  - Ölçeklerin en koyu ucu bilerek orta tonda bırakıldı; böylece hücre üstündeki
    siyah sayılar her renkte okunur.
  - Traceback yolu: küçük matrislerde (en fazla 40 harf) yol hücreleri koyu çerçeveyle
    işaretlenir, hücredeki skor okunur kalır; büyük matrislerde koyu bir çizgiyle çizilir.
  - Renkli hizalamada renk tek başına anlam taşımaz: eşleşme '|', uyuşmazlık '.'
    işaretiyle de gösterilir (renk körlüğü için).
"""
from __future__ import annotations

import html

import plotly.graph_objects as go

from .models import AlignmentResult

# --- Isı haritası renkleri ----------------------------------------------------
SIRALI_OLCEK = [[0.0, "#cce3fd"], [0.5, "#6aabf1"], [1.0, "#2370cd"]]
IKI_YONLU_OLCEK = [
    [0.0, "#ec4647"], [0.25, "#f5a3a3"],    # negatif skorlar
    [0.5, "#efefef"],                        # 0
    [0.75, "#84b9f3"], [1.0, "#2370cd"],     # pozitif skorlar
]
YOL_RENGI = "#191919"
SAYI_RENGI = "#191919"

# --- Hizalama renkleri (yarı saydam: açık ve koyu temada çalışır) ------------
ARKA_PLAN = {
    "eslesme": "rgba(37, 125, 224, 0.22)",      # mavi
    "uyusmazlik": "rgba(244, 114, 48, 0.32)",   # turuncu
    "bosluk": "rgba(156, 156, 156, 0.25)",      # gri
}
ISARET = {"eslesme": "|", "uyusmazlik": ".", "bosluk": " "}
SATIR_UZUNLUGU = 60


def plot_matrix(result: AlignmentResult) -> go.Figure:
    """DP matrisini Plotly ısı haritası olarak çizer, traceback yolunu üstüne işler.

    Satırlar 1. dizinin, sütunlar 2. dizinin harfleridir; (0, 0) sol üst köşededir.
    Dizi uzunluğu io_utils.MAX_HEATMAP_LENGTH'i aşıyorsa çağrılmaz (arayüz karar verir).
    """
    matris = result.matrix
    n, m = matris.shape[0] - 1, matris.shape[1] - 1
    en_buyuk = max(n, m)
    global_mi = result.mode == "global"

    satir_harfleri = ["–"] + list(result.seq1)
    sutun_harfleri = ["–"] + list(result.seq2)
    harf_ciftleri = [[f"{satir_harfleri[i]} / {sutun_harfleri[j]}" for j in range(m + 1)]
                     for i in range(n + 1)]

    kucuk = en_buyuk <= 20     # hücre içine sayı yazılacak kadar küçük
    orta = en_buyuk <= 40      # hücreler arasında boşluk bırakılacak kadar küçük

    isi = go.Heatmap(
        z=matris,
        x=list(range(m + 1)),
        y=list(range(n + 1)),
        customdata=harf_ciftleri,
        colorscale=IKI_YONLU_OLCEK if global_mi else SIRALI_OLCEK,
        zmid=0 if global_mi else None,
        zmin=None if global_mi else 0,
        xgap=2 if orta else 0,
        ygap=2 if orta else 0,
        texttemplate="%{z:.4~g}" if kucuk else None,
        textfont={"color": SAYI_RENGI, "size": 12},
        hovertemplate=(
            "Satır %{y}, sütun %{x}<br>Harfler: %{customdata}<br>Skor: %{z:.4~g}<extra></extra>"
        ),
        colorbar={"title": {"text": "Skor"}, "thickness": 12, "outlinewidth": 0},
    )
    sekil = go.Figure(isi)

    if result.path:
        # Küçük matrislerde yol hücreleri çerçeveyle işaretlenir ve çizgi soluk kalır;
        # böylece yol üzerindeki skorlar okunabilir. Büyük matrislerde yalnızca çizgi çizilir.
        sekil.add_trace(go.Scatter(
            x=[j for _, j in result.path],
            y=[i for i, _ in result.path],
            mode="lines",
            line={"color": "rgba(25, 25, 25, 0.35)" if orta else YOL_RENGI, "width": 1.5 if orta else 2},
            hoverinfo="skip",
            showlegend=False,
            name="Traceback yolu",
        ))
        if orta:
            for i, j in result.path:
                sekil.add_shape(
                    type="rect", x0=j - 0.5, x1=j + 0.5, y0=i - 0.5, y1=i + 0.5,
                    line={"color": YOL_RENGI, "width": 2.5}, fillcolor="rgba(0,0,0,0)",
                )

    # Harfleri eksende göster; çok uzun dizilerde yalnızca konum numaraları kalsın
    x_eksen = {"title": {"text": "2. dizi"}, "side": "top", "showgrid": False, "zeroline": False,
               "ticks": "", "constrain": "domain"}
    y_eksen = {"title": {"text": "1. dizi"}, "autorange": "reversed", "showgrid": False,
               "zeroline": False, "ticks": "", "scaleanchor": "x", "constrain": "domain"}
    if m <= 60:
        x_eksen.update(tickmode="array", tickvals=list(range(m + 1)), ticktext=sutun_harfleri)
    if n <= 60:
        y_eksen.update(tickmode="array", tickvals=list(range(n + 1)), ticktext=satir_harfleri)

    # Boyut hücre sayısına göre: kare hücreler, renk çubuğu matrisin hemen yanında
    hucre = 32 if en_buyuk <= 20 else 16 if en_buyuk <= 60 else 4
    sekil.update_layout(
        xaxis=x_eksen,
        yaxis=y_eksen,
        width=min(1100, max(380, hucre * (m + 1) + 190)),
        height=min(900, max(320, hucre * (n + 1) + 110)),
        margin={"l": 60, "r": 20, "t": 70, "b": 20},
        plot_bgcolor="rgba(0,0,0,0)",
    )
    return sekil


def _baslangic_konumlari(result: AlignmentResult) -> tuple[int, int]:
    """Hizalamanın her dizide kaçıncı harften başladığı (1'den sayarak)."""
    if result.mode == "global" or not result.path:
        return 1, 1
    i0, j0 = result.path[0]
    return i0 + 1, j0 + 1


def _sutun_turu(a: str, b: str) -> str:
    if a == "-" or b == "-":
        return "bosluk"
    return "eslesme" if a == b else "uyusmazlik"


def render_alignment(result: AlignmentResult) -> str:
    """Hizalamayı renkli HTML olarak döndürür: eşleşme, uyuşmazlık ve boşluk ayrı renkte.

    Arayüzde st.markdown(html, unsafe_allow_html=True) ile gösterilir.
    Her satırda 60 sütun ve satır başı/sonu konum numaraları vardır.
    """
    if not result.aligned1:
        return "<p>Pozitif skorlu bir bölge bulunamadı; lokal hizalama boş.</p>"

    hiz1, hiz2 = result.aligned1, result.aligned2
    konum1, konum2 = _baslangic_konumlari(result)
    bloklar = []

    for bas in range(0, len(hiz1), SATIR_UZUNLUGU):
        parca1 = hiz1[bas:bas + SATIR_UZUNLUGU]
        parca2 = hiz2[bas:bas + SATIR_UZUNLUGU]
        ust, orta, alt = [], [], []
        for a, b in zip(parca1, parca2):
            tur = _sutun_turu(a, b)
            stil = f"background:{ARKA_PLAN[tur]}"
            ust.append(f'<span style="{stil}">{html.escape(a)}</span>')
            orta.append(ISARET[tur])
            alt.append(f'<span style="{stil}">{html.escape(b)}</span>')

        son1 = konum1 + sum(c != "-" for c in parca1) - 1
        son2 = konum2 + sum(c != "-" for c in parca2) - 1
        bloklar.append(
            f"{'1. dizi':<9}{konum1:>5} {''.join(ust)} {son1}<br>"
            f"{'':<9}{'':>5} {''.join(orta)}<br>"
            f"{'2. dizi':<9}{konum2:>5} {''.join(alt)} {son2}"
        )
        konum1, konum2 = son1 + 1, son2 + 1

    aciklama = " &nbsp; ".join(
        f'<span style="background:{ARKA_PLAN[tur]};padding:0 4px">{isaret.strip() or "&nbsp;"}</span> {ad}'
        for tur, isaret, ad in [
            ("eslesme", "|", "eşleşme"),
            ("uyusmazlik", ".", "uyuşmazlık"),
            ("bosluk", " ", "boşluk"),
        ]
    )
    return (
        '<div style="font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;'
        'font-size:14px;line-height:1.55;overflow-x:auto;">'
        f'<div style="white-space:pre;">{"<br><br>".join(bloklar)}</div>'
        f'<div style="margin-top:10px;font-size:13px;opacity:0.8;">{aciklama}</div>'
        "</div>"
    )
