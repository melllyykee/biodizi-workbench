# Modüller arası sözleşme

Üç modül birbiriyle yalnızca aşağıdaki fonksiyonlar ve `biodizi/models.py` içindeki iki paket (`Scoring`, `AlignmentResult`) üzerinden konuşur. Bir isim ya da alan değişecekse önce WhatsApp grubunda konuşulur, sonra bu dosya ve `models.py` birlikte güncellenir.

Ayrıntılı plan ve tüm kararlar ekip dokümanında: BioDizi-Workbench – Proje Teklifi ve Sözleşme Taslağı.

## Fonksiyonlar

| Modül | Fonksiyon | Yazan | Ne alır | Ne verir |
| --- | --- | --- | --- | --- |
| io_utils.py | `read_sequences(source)` | Melike | Yapıştırılan metin ya da yüklenen dosya | `[(ad, dizi), ...]` |
| io_utils.py | `detect_type(seq)` | Melike | Tek dizi | `"DNA"`, `"RNA"` veya `"protein"` |
| io_utils.py | `get_scoring(seq_type, matrix_name, match, mismatch, gap)` | Melike | Dizi türü ve kullanıcının ayarları | `Scoring` |
| io_utils.py | `check_pair(seq1, seq2, scoring)` | Melike | İki dizi ve `Scoring` | Sorun yoksa hiçbir şey, varsa `ValueError` |
| alignment.py | `needleman_wunsch(seq1, seq2, scoring)` | Ayşe | İki dizi ve `Scoring` | `AlignmentResult` |
| alignment.py | `smith_waterman(seq1, seq2, scoring)` | Ayşe | İki dizi ve `Scoring` | `AlignmentResult` |
| plots.py | `plot_matrix(result)` | Zeynep | `AlignmentResult` | Plotly ısı haritası |
| plots.py | `render_alignment(result)` | Zeynep | `AlignmentResult` | Renkli hizalama (HTML) |
| app.py | Ana sayfa | Zeynep | Kullanıcı girişi | Yukarıdakileri sırayla çağırır |

## Kurallar

- Diziler modüller arasında büyük harfli düz metin (`str`) olarak taşınır. Biopython nesneleri yalnızca `io_utils.py` içinde kalır.
- Hatalı girişte fonksiyon anlaşılır, Türkçe bir mesajla `ValueError` fırlatır. Arayüz bunu yakalayıp `st.error` ile gösterir; fonksiyonlar ekrana bir şey yazmaz.
- Hizalama yalnızca `scoring.pair(a, b)` ve `scoring.gap` kullanır. Cezalar negatif sayıdır, gap doğrusaldır.
- Traceback'te eşit skorlarda öncelik: çapraz, sonra yukarı, sonra sol.
- `identity` = eşleşen sütun sayısı / hizalama uzunluğu × 100.
- `path` baştan sona sıralıdır. Lokal hizalamada traceback'in durduğu hücreden en yüksek skorlu hücreye gider.

## Kararlar

| Konu | Karar |
| --- | --- |
| DNA/RNA varsayılan puanları | Eşleşme +1, uyuşmazlık −1, gap −2 |
| Protein varsayılanı | BLOSUM62, gap −8 |
| Desteklenen matrisler | BLOSUM62, PAM250 |
| Kabul edilen dosyalar | .fasta, .fa, .faa, .fna, .txt; en fazla 1 MB |
| Giriş biçimi | FASTA zorunlu ('>' başlık satırı), en az 2 dizi |
| Uzunluk sınırları | Hizalama en fazla 1000 harf, ısı haritası en fazla 200 harf |
| Python sürümü | 3.10 veya üstü |
