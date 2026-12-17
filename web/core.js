// BioDizi-Workbench web sürümü: hizalama çekirdeği ve giriş kontrolleri.
// Python projesindeki biodizi/io_utils.py, biodizi/alignment.py ve biodizi/plots.py
// (render_alignment) ile aynı kuralları uygular; sonuçlar Python sürümüyle karşılaştırılarak test edildi.

// --- Kararlar (docs/sozlesme.md ile aynı) -------------------------------------
export const ALLOWED_EXTENSIONS = [".fasta", ".fa", ".faa", ".fna", ".txt"];
export const MAX_FILE_BYTES = 1000000;
export const MAX_ALIGN_LENGTH = 1000;
export const MAX_HEATMAP_LENGTH = 200;
export const DEFAULT_MATCH = 1, DEFAULT_MISMATCH = -1, DEFAULT_DNA_GAP = -2;
export const DEFAULT_PROTEIN_MATRIX = "BLOSUM62", DEFAULT_PROTEIN_GAP = -8;
export const SUPPORTED_MATRICES = ["BLOSUM62", "PAM250"];
export const FASTA_ORNEGI = ">dizi1\nGATTACA\n>dizi2\nGCATGCG";

// Biopython'un substitution_matrices modülünden alınan skor matrisleri
const MATRIS_VERISI = {"BLOSUM62": {"alphabet": "ARNDCQEGHILKMFPSTWYVBZX*", "rows": [[4.0, -1.0, -2.0, -2.0, 0.0, -1.0, -1.0, 0.0, -2.0, -1.0, -1.0, -1.0, -1.0, -2.0, -1.0, 1.0, 0.0, -3.0, -2.0, 0.0, -2.0, -1.0, 0.0, -4.0], [-1.0, 5.0, 0.0, -2.0, -3.0, 1.0, 0.0, -2.0, 0.0, -3.0, -2.0, 2.0, -1.0, -3.0, -2.0, -1.0, -1.0, -3.0, -2.0, -3.0, -1.0, 0.0, -1.0, -4.0], [-2.0, 0.0, 6.0, 1.0, -3.0, 0.0, 0.0, 0.0, 1.0, -3.0, -3.0, 0.0, -2.0, -3.0, -2.0, 1.0, 0.0, -4.0, -2.0, -3.0, 3.0, 0.0, -1.0, -4.0], [-2.0, -2.0, 1.0, 6.0, -3.0, 0.0, 2.0, -1.0, -1.0, -3.0, -4.0, -1.0, -3.0, -3.0, -1.0, 0.0, -1.0, -4.0, -3.0, -3.0, 4.0, 1.0, -1.0, -4.0], [0.0, -3.0, -3.0, -3.0, 9.0, -3.0, -4.0, -3.0, -3.0, -1.0, -1.0, -3.0, -1.0, -2.0, -3.0, -1.0, -1.0, -2.0, -2.0, -1.0, -3.0, -3.0, -2.0, -4.0], [-1.0, 1.0, 0.0, 0.0, -3.0, 5.0, 2.0, -2.0, 0.0, -3.0, -2.0, 1.0, 0.0, -3.0, -1.0, 0.0, -1.0, -2.0, -1.0, -2.0, 0.0, 3.0, -1.0, -4.0], [-1.0, 0.0, 0.0, 2.0, -4.0, 2.0, 5.0, -2.0, 0.0, -3.0, -3.0, 1.0, -2.0, -3.0, -1.0, 0.0, -1.0, -3.0, -2.0, -2.0, 1.0, 4.0, -1.0, -4.0], [0.0, -2.0, 0.0, -1.0, -3.0, -2.0, -2.0, 6.0, -2.0, -4.0, -4.0, -2.0, -3.0, -3.0, -2.0, 0.0, -2.0, -2.0, -3.0, -3.0, -1.0, -2.0, -1.0, -4.0], [-2.0, 0.0, 1.0, -1.0, -3.0, 0.0, 0.0, -2.0, 8.0, -3.0, -3.0, -1.0, -2.0, -1.0, -2.0, -1.0, -2.0, -2.0, 2.0, -3.0, 0.0, 0.0, -1.0, -4.0], [-1.0, -3.0, -3.0, -3.0, -1.0, -3.0, -3.0, -4.0, -3.0, 4.0, 2.0, -3.0, 1.0, 0.0, -3.0, -2.0, -1.0, -3.0, -1.0, 3.0, -3.0, -3.0, -1.0, -4.0], [-1.0, -2.0, -3.0, -4.0, -1.0, -2.0, -3.0, -4.0, -3.0, 2.0, 4.0, -2.0, 2.0, 0.0, -3.0, -2.0, -1.0, -2.0, -1.0, 1.0, -4.0, -3.0, -1.0, -4.0], [-1.0, 2.0, 0.0, -1.0, -3.0, 1.0, 1.0, -2.0, -1.0, -3.0, -2.0, 5.0, -1.0, -3.0, -1.0, 0.0, -1.0, -3.0, -2.0, -2.0, 0.0, 1.0, -1.0, -4.0], [-1.0, -1.0, -2.0, -3.0, -1.0, 0.0, -2.0, -3.0, -2.0, 1.0, 2.0, -1.0, 5.0, 0.0, -2.0, -1.0, -1.0, -1.0, -1.0, 1.0, -3.0, -1.0, -1.0, -4.0], [-2.0, -3.0, -3.0, -3.0, -2.0, -3.0, -3.0, -3.0, -1.0, 0.0, 0.0, -3.0, 0.0, 6.0, -4.0, -2.0, -2.0, 1.0, 3.0, -1.0, -3.0, -3.0, -1.0, -4.0], [-1.0, -2.0, -2.0, -1.0, -3.0, -1.0, -1.0, -2.0, -2.0, -3.0, -3.0, -1.0, -2.0, -4.0, 7.0, -1.0, -1.0, -4.0, -3.0, -2.0, -2.0, -1.0, -2.0, -4.0], [1.0, -1.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, -2.0, -2.0, 0.0, -1.0, -2.0, -1.0, 4.0, 1.0, -3.0, -2.0, -2.0, 0.0, 0.0, 0.0, -4.0], [0.0, -1.0, 0.0, -1.0, -1.0, -1.0, -1.0, -2.0, -2.0, -1.0, -1.0, -1.0, -1.0, -2.0, -1.0, 1.0, 5.0, -2.0, -2.0, 0.0, -1.0, -1.0, 0.0, -4.0], [-3.0, -3.0, -4.0, -4.0, -2.0, -2.0, -3.0, -2.0, -2.0, -3.0, -2.0, -3.0, -1.0, 1.0, -4.0, -3.0, -2.0, 11.0, 2.0, -3.0, -4.0, -3.0, -2.0, -4.0], [-2.0, -2.0, -2.0, -3.0, -2.0, -1.0, -2.0, -3.0, 2.0, -1.0, -1.0, -2.0, -1.0, 3.0, -3.0, -2.0, -2.0, 2.0, 7.0, -1.0, -3.0, -2.0, -1.0, -4.0], [0.0, -3.0, -3.0, -3.0, -1.0, -2.0, -2.0, -3.0, -3.0, 3.0, 1.0, -2.0, 1.0, -1.0, -2.0, -2.0, 0.0, -3.0, -1.0, 4.0, -3.0, -2.0, -1.0, -4.0], [-2.0, -1.0, 3.0, 4.0, -3.0, 0.0, 1.0, -1.0, 0.0, -3.0, -4.0, 0.0, -3.0, -3.0, -2.0, 0.0, -1.0, -4.0, -3.0, -3.0, 4.0, 1.0, -1.0, -4.0], [-1.0, 0.0, 0.0, 1.0, -3.0, 3.0, 4.0, -2.0, 0.0, -3.0, -3.0, 1.0, -1.0, -3.0, -1.0, 0.0, -1.0, -3.0, -2.0, -2.0, 1.0, 4.0, -1.0, -4.0], [0.0, -1.0, -1.0, -1.0, -2.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -2.0, 0.0, 0.0, -2.0, -1.0, -1.0, -1.0, -1.0, -1.0, -4.0], [-4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, -4.0, 1.0]]}, "PAM250": {"alphabet": "ARNDCQEGHILKMFPSTWYVBZX*", "rows": [[2.0, -2.0, 0.0, 0.0, -2.0, 0.0, 0.0, 1.0, -1.0, -1.0, -2.0, -1.0, -1.0, -3.0, 1.0, 1.0, 1.0, -6.0, -3.0, 0.0, 0.0, 0.0, 0.0, -8.0], [-2.0, 6.0, 0.0, -1.0, -4.0, 1.0, -1.0, -3.0, 2.0, -2.0, -3.0, 3.0, 0.0, -4.0, 0.0, 0.0, -1.0, 2.0, -4.0, -2.0, -1.0, 0.0, -1.0, -8.0], [0.0, 0.0, 2.0, 2.0, -4.0, 1.0, 1.0, 0.0, 2.0, -2.0, -3.0, 1.0, -2.0, -3.0, 0.0, 1.0, 0.0, -4.0, -2.0, -2.0, 2.0, 1.0, 0.0, -8.0], [0.0, -1.0, 2.0, 4.0, -5.0, 2.0, 3.0, 1.0, 1.0, -2.0, -4.0, 0.0, -3.0, -6.0, -1.0, 0.0, 0.0, -7.0, -4.0, -2.0, 3.0, 3.0, -1.0, -8.0], [-2.0, -4.0, -4.0, -5.0, 12.0, -5.0, -5.0, -3.0, -3.0, -2.0, -6.0, -5.0, -5.0, -4.0, -3.0, 0.0, -2.0, -8.0, 0.0, -2.0, -4.0, -5.0, -3.0, -8.0], [0.0, 1.0, 1.0, 2.0, -5.0, 4.0, 2.0, -1.0, 3.0, -2.0, -2.0, 1.0, -1.0, -5.0, 0.0, -1.0, -1.0, -5.0, -4.0, -2.0, 1.0, 3.0, -1.0, -8.0], [0.0, -1.0, 1.0, 3.0, -5.0, 2.0, 4.0, 0.0, 1.0, -2.0, -3.0, 0.0, -2.0, -5.0, -1.0, 0.0, 0.0, -7.0, -4.0, -2.0, 3.0, 3.0, -1.0, -8.0], [1.0, -3.0, 0.0, 1.0, -3.0, -1.0, 0.0, 5.0, -2.0, -3.0, -4.0, -2.0, -3.0, -5.0, 0.0, 1.0, 0.0, -7.0, -5.0, -1.0, 0.0, 0.0, -1.0, -8.0], [-1.0, 2.0, 2.0, 1.0, -3.0, 3.0, 1.0, -2.0, 6.0, -2.0, -2.0, 0.0, -2.0, -2.0, 0.0, -1.0, -1.0, -3.0, 0.0, -2.0, 1.0, 2.0, -1.0, -8.0], [-1.0, -2.0, -2.0, -2.0, -2.0, -2.0, -2.0, -3.0, -2.0, 5.0, 2.0, -2.0, 2.0, 1.0, -2.0, -1.0, 0.0, -5.0, -1.0, 4.0, -2.0, -2.0, -1.0, -8.0], [-2.0, -3.0, -3.0, -4.0, -6.0, -2.0, -3.0, -4.0, -2.0, 2.0, 6.0, -3.0, 4.0, 2.0, -3.0, -3.0, -2.0, -2.0, -1.0, 2.0, -3.0, -3.0, -1.0, -8.0], [-1.0, 3.0, 1.0, 0.0, -5.0, 1.0, 0.0, -2.0, 0.0, -2.0, -3.0, 5.0, 0.0, -5.0, -1.0, 0.0, 0.0, -3.0, -4.0, -2.0, 1.0, 0.0, -1.0, -8.0], [-1.0, 0.0, -2.0, -3.0, -5.0, -1.0, -2.0, -3.0, -2.0, 2.0, 4.0, 0.0, 6.0, 0.0, -2.0, -2.0, -1.0, -4.0, -2.0, 2.0, -2.0, -2.0, -1.0, -8.0], [-3.0, -4.0, -3.0, -6.0, -4.0, -5.0, -5.0, -5.0, -2.0, 1.0, 2.0, -5.0, 0.0, 9.0, -5.0, -3.0, -3.0, 0.0, 7.0, -1.0, -4.0, -5.0, -2.0, -8.0], [1.0, 0.0, 0.0, -1.0, -3.0, 0.0, -1.0, 0.0, 0.0, -2.0, -3.0, -1.0, -2.0, -5.0, 6.0, 1.0, 0.0, -6.0, -5.0, -1.0, -1.0, 0.0, -1.0, -8.0], [1.0, 0.0, 1.0, 0.0, 0.0, -1.0, 0.0, 1.0, -1.0, -1.0, -3.0, 0.0, -2.0, -3.0, 1.0, 2.0, 1.0, -2.0, -3.0, -1.0, 0.0, 0.0, 0.0, -8.0], [1.0, -1.0, 0.0, 0.0, -2.0, -1.0, 0.0, 0.0, -1.0, 0.0, -2.0, 0.0, -1.0, -3.0, 0.0, 1.0, 3.0, -5.0, -3.0, 0.0, 0.0, -1.0, 0.0, -8.0], [-6.0, 2.0, -4.0, -7.0, -8.0, -5.0, -7.0, -7.0, -3.0, -5.0, -2.0, -3.0, -4.0, 0.0, -6.0, -2.0, -5.0, 17.0, 0.0, -6.0, -5.0, -6.0, -4.0, -8.0], [-3.0, -4.0, -2.0, -4.0, 0.0, -4.0, -4.0, -5.0, 0.0, -1.0, -1.0, -4.0, -2.0, 7.0, -5.0, -3.0, -3.0, 0.0, 10.0, -2.0, -3.0, -4.0, -2.0, -8.0], [0.0, -2.0, -2.0, -2.0, -2.0, -2.0, -2.0, -1.0, -2.0, 4.0, 2.0, -2.0, 2.0, -1.0, -1.0, -1.0, 0.0, -6.0, -2.0, 4.0, -2.0, -2.0, -1.0, -8.0], [0.0, -1.0, 2.0, 3.0, -4.0, 1.0, 3.0, 0.0, 1.0, -2.0, -3.0, 1.0, -2.0, -4.0, -1.0, 0.0, 0.0, -5.0, -3.0, -2.0, 3.0, 2.0, -1.0, -8.0], [0.0, 0.0, 1.0, 3.0, -5.0, 3.0, 3.0, 0.0, 2.0, -2.0, -3.0, 0.0, -2.0, -5.0, 0.0, 0.0, -1.0, -6.0, -4.0, -2.0, 2.0, 3.0, -1.0, -8.0], [0.0, -1.0, 0.0, -1.0, -3.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -2.0, -1.0, 0.0, 0.0, -4.0, -2.0, -1.0, -1.0, -1.0, -1.0, -8.0], [-8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, -8.0, 1.0]]}};
// data/examples klasöründeki örnek dosyalar
export const ORNEK_DOSYALAR = {"coklu_dna.fasta": ">dizi1 uydurma\nACGTACGTTAGC\n>dizi2 uydurma\nACGTTCGTAGC\n>dizi3 uydurma\nTTGCACGTACG\n", "dna_ornek.fasta": ">dizi1 ders ornegi\nGATTACA\n>dizi2 ders ornegi\nGCATGCG\n", "hatali_bos.fasta": "", "hatali_format.txt": "GATTACAGCATGCG\n", "hatali_gecersiz_harf.fasta": ">dizi1\nGATTACA\n>dizi2 gecersiz karakter\nATGC#12\n", "hatali_tek_dizi.fasta": ">tek_dizi\nGATTACA\n", "protein_ornek.fasta": ">dizi1 ders ornegi\nHEAGAWGHEE\n>dizi2 ders ornegi\nPAWHEAE\n", "uzun_dna.fasta": ">ornek_a uzun dizi\nCCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGA\nTCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTGGGATGATCAGTGGGTAAAGG\n>ornek_b mutasyonlu\nCCGTAATGCCTTTACCTAACAGGGTTTTTCGAACTCGTGCGCGACGGAATTAGATCAGTT\nAAATGGAAGAAAACTGGTAGGGCTTTTAGTCGTGGGATGATCGGTGGGTAAAGG\n"};

const DNA = new Set("ACGTN"), RNA = new Set("ACGUN");
const GECERLI = new Set("ABCDEFGHIJKLMNOPQRSTUVWXYZ*");

function hata(mesaj) { const e = new Error(mesaj); e.kullanici = true; return e; }
const altKume = (a, b) => [...a].every((x) => b.has(x));

// --- Okuma ---------------------------------------------------------------------
export function dosyadanMetin(ad, baytlar) {
  const nokta = ad.lastIndexOf(".");
  const uzanti = nokta > 0 ? ad.slice(nokta).toLowerCase() : "";
  if (!ALLOWED_EXTENSIONS.includes(uzanti)) {
    throw hata(`Desteklenmeyen dosya türü: '${uzanti || "uzantısız"}'. Kabul edilenler: ${ALLOWED_EXTENSIONS.join(", ")}`);
  }
  if (baytlar.length > MAX_FILE_BYTES) {
    throw hata(`Dosya ${MAX_FILE_BYTES / 1000000} MB'tan büyük. Daha küçük bir dosya yükleyin.`);
  }
  try {
    return new TextDecoder("utf-8", { fatal: true }).decode(baytlar);
  } catch {
    throw hata("Dosya metin olarak okunamadı. FASTA dosyası düz metin (UTF-8) olmalı.");
  }
}

export function readSequences(kaynakMetin) {
  if (new TextEncoder().encode(kaynakMetin).length > MAX_FILE_BYTES) {
    throw hata(`Metin ${MAX_FILE_BYTES / 1000000} MB'tan büyük.`);
  }
  const metin = kaynakMetin.trim();
  if (!metin) throw hata("Giriş boş. En az iki dizi içeren bir FASTA metni girin.");
  if (!metin.startsWith(">")) {
    throw hata("Giriş FASTA formatında değil. Her dizi '>' ile başlayan bir başlık satırıyla başlamalı, örneğin:\n\n" + FASTA_ORNEGI);
  }
  const kayitlar = [];
  for (const satir of metin.split(/\r?\n/)) {
    if (satir.startsWith(">")) kayitlar.push({ baslik: satir.slice(1).trim(), parcalar: [] });
    else kayitlar[kayitlar.length - 1].parcalar.push(satir);
  }
  const diziler = [];
  for (const k of kayitlar) {
    const ilkKelime = k.baslik.split(/\s+/)[0] || "";
    const ad = k.baslik || ilkKelime || `dizi${diziler.length + 1}`;
    const dizi = k.parcalar.join("").replace(/\s+/g, "").toUpperCase();
    if (!dizi) throw hata(`'${ad}' başlıklı kayıtta dizi yok.`);
    const gecersiz = [...new Set(dizi)].filter((c) => !GECERLI.has(c)).sort();
    if (gecersiz.length) {
      throw hata(`'${ad}' dizisinde geçersiz karakter var: ${gecersiz.join(" ")}. Yalnızca harfler (proteinde ayrıca '*') kullanılabilir.`);
    }
    if (dizi.length > MAX_ALIGN_LENGTH) {
      throw hata(`'${ad}' dizisi ${dizi.length} harf. En fazla ${MAX_ALIGN_LENGTH} harflik diziler hizalanabilir.`);
    }
    diziler.push([ad, dizi]);
  }
  if (diziler.length < 2) throw hata(`En az iki dizi gerekli, girişte ${diziler.length} dizi var.`);
  return diziler;
}

export function detectType(dizi) {
  const harfler = new Set(dizi.toUpperCase());
  if (!harfler.size) throw hata("Boş dizinin türü belirlenemez.");
  if (altKume(harfler, DNA)) return "DNA";
  if (altKume(harfler, RNA)) return "RNA";
  if (altKume(harfler, new Set([...DNA, ...RNA]))) throw hata("Dizide hem T hem U var; DNA mı RNA mı olduğu anlaşılamadı.");
  return "protein";
}

// --- Puanlama --------------------------------------------------------------------
function matrisYukle(ad) {
  const v = MATRIS_VERISI[ad], m = {};
  [...v.alphabet].forEach((a, i) => { m[a] = {}; [...v.alphabet].forEach((b, j) => { m[a][b] = v.rows[i][j]; }); });
  return { ad, alphabet: v.alphabet, m };
}

export function getScoring(seqType, matrixName = null, match = DEFAULT_MATCH, mismatch = DEFAULT_MISMATCH, gap = null) {
  if (!["DNA", "RNA", "protein"].includes(seqType)) throw hata(`Bilinmeyen dizi türü: ${seqType}`);
  if (gap === null) gap = seqType === "protein" ? DEFAULT_PROTEIN_GAP : DEFAULT_DNA_GAP;
  if (gap > 0) throw hata("Boşluk (gap) cezası sıfır ya da negatif olmalı, örneğin -2.");
  if (seqType === "protein") {
    const ad = matrixName || DEFAULT_PROTEIN_MATRIX;
    if (!SUPPORTED_MATRICES.includes(ad)) throw hata(`Desteklenmeyen matris: ${ad}. Seçenekler: ${SUPPORTED_MATRICES.join(", ")}`);
    return puanlama("protein", match, mismatch, gap, matrisYukle(ad));
  }
  if (match <= 0) throw hata("Eşleşme puanı pozitif olmalı, örneğin +1.");
  if (mismatch >= match) throw hata("Uyuşmazlık puanı eşleşme puanından küçük olmalı.");
  return puanlama(seqType, match, mismatch, gap, null);
}

function puanlama(seqType, match, mismatch, gap, matrix) {
  return {
    seqType, match, mismatch, gap, matrix,
    pair(a, b) { return matrix ? matrix.m[a][b] : (a === b ? match : mismatch); },
  };
}

export function checkPair(seq1, seq2, scoring) {
  const t1 = detectType(seq1), t2 = detectType(seq2);
  if (t1 !== t2) throw hata(`Diziler farklı türde: 1. dizi ${t1}, 2. dizi ${t2}. Aynı türde iki dizi seçin.`);
  if (t1 !== scoring.seqType) throw hata(`Puanlama ${scoring.seqType} için ayarlanmış ama diziler ${t1}.`);
  if (scoring.matrix) {
    const eksik = [...new Set(seq1 + seq2)].filter((c) => !scoring.matrix.alphabet.includes(c)).sort();
    if (eksik.length) {
      throw hata(`Şu harfler seçilen skor matrisinde yok: ${eksik.join(" ")}. Bu harfleri çıkarın ya da bilinmeyen amino asit için 'X' kullanın.`);
    }
  }
}

// --- Hizalama --------------------------------------------------------------------
const CAPRAZ = 0, YUKARI = 1, SOL = 2, DUR = 3;

function puanSatirlari(seq1, seq2, scoring) {
  const p = {};
  for (const a of new Set(seq1)) p[a] = [...seq2].map((b) => scoring.pair(a, b));
  return p;
}

// Eşitlikte öncelik: çapraz > yukarı > sol
function enIyi(c, y, s) {
  if (c >= y && c >= s) return [c, CAPRAZ];
  if (y >= s) return [y, YUKARI];
  return [s, SOL];
}

function geriIzle(seq1, seq2, yon, i, j) {
  const h1 = [], h2 = [], yol = [[i, j]];
  for (;;) {
    const adim = yon[i][j];
    if (adim === CAPRAZ) { i--; j--; h1.push(seq1[i]); h2.push(seq2[j]); }
    else if (adim === YUKARI) { i--; h1.push(seq1[i]); h2.push("-"); }
    else if (adim === SOL) { j--; h1.push("-"); h2.push(seq2[j]); }
    else break;
    yol.push([i, j]);
  }
  return [h1.reverse().join(""), h2.reverse().join(""), yol.reverse()];
}

function istatistik(h1, h2) {
  let eslesen = 0;
  for (let k = 0; k < h1.length; k++) if (h1[k] === h2[k] && h1[k] !== "-") eslesen++;
  const ozdeslik = h1.length ? (100 * eslesen) / h1.length : 0;
  const bosluk = (h1.match(/-/g) || []).length + (h2.match(/-/g) || []).length;
  return [ozdeslik, bosluk];
}

export function needlemanWunsch(seq1, seq2, scoring) {
  const n = seq1.length, m = seq2.length, gap = scoring.gap, puan = puanSatirlari(seq1, seq2, scoring);
  const F = Array.from({ length: n + 1 }, () => new Array(m + 1).fill(0));
  const yon = Array.from({ length: n + 1 }, () => new Array(m + 1).fill(DUR));
  for (let j = 1; j <= m; j++) { F[0][j] = j * gap; yon[0][j] = SOL; }
  for (let i = 1; i <= n; i++) {
    F[i][0] = i * gap; yon[i][0] = YUKARI;
    const onceki = F[i - 1], simdiki = F[i], yi = yon[i], sp = puan[seq1[i - 1]];
    for (let j = 1; j <= m; j++) {
      const [d, a] = enIyi(onceki[j - 1] + sp[j - 1], onceki[j] + gap, simdiki[j - 1] + gap);
      simdiki[j] = d; yi[j] = a;
    }
  }
  const [h1, h2, yol] = geriIzle(seq1, seq2, yon, n, m);
  const [ozdeslik, bosluk] = istatistik(h1, h2);
  return { mode: "global", seq1, seq2, aligned1: h1, aligned2: h2, score: F[n][m], identity: ozdeslik, gaps: bosluk, matrix: F, path: yol };
}

export function smithWaterman(seq1, seq2, scoring) {
  const n = seq1.length, m = seq2.length, gap = scoring.gap, puan = puanSatirlari(seq1, seq2, scoring);
  const H = Array.from({ length: n + 1 }, () => new Array(m + 1).fill(0));
  const yon = Array.from({ length: n + 1 }, () => new Array(m + 1).fill(DUR));
  let best = 0, bi = 0, bj = 0;
  for (let i = 1; i <= n; i++) {
    const onceki = H[i - 1], simdiki = H[i], yi = yon[i], sp = puan[seq1[i - 1]];
    for (let j = 1; j <= m; j++) {
      let [d, a] = enIyi(onceki[j - 1] + sp[j - 1], onceki[j] + gap, simdiki[j - 1] + gap);
      if (d <= 0) { d = 0; a = DUR; }
      simdiki[j] = d; yi[j] = a;
      if (d > best) { best = d; bi = i; bj = j; }
    }
  }
  if (best === 0) {
    return { mode: "local", seq1, seq2, aligned1: "", aligned2: "", score: 0, identity: 0, gaps: 0, matrix: H, path: [] };
  }
  const [h1, h2, yol] = geriIzle(seq1, seq2, yon, bi, bj);
  const [ozdeslik, bosluk] = istatistik(h1, h2);
  return { mode: "local", seq1, seq2, aligned1: h1, aligned2: h2, score: best, identity: ozdeslik, gaps: bosluk, matrix: H, path: yol };
}

// --- Gösterim ----------------------------------------------------------------------
const ARKA_PLAN = {
  eslesme: "rgba(37, 125, 224, 0.22)",
  uyusmazlik: "rgba(244, 114, 48, 0.32)",
  bosluk: "rgba(156, 156, 156, 0.25)",
};
const ISARET = { eslesme: "|", uyusmazlik: ".", bosluk: " " };
const kac = (s) => s.replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const sutunTuru = (a, b) => (a === "-" || b === "-" ? "bosluk" : a === b ? "eslesme" : "uyusmazlik");
const sag = (s, w) => String(s).padStart(w);
const solHiza = (s, w) => String(s).padEnd(w);

export function renderAlignment(r) {
  if (!r.aligned1) return "<p>Pozitif skorlu bir bölge bulunamadı; lokal hizalama boş.</p>";
  let [k1, k2] = r.mode === "global" || !r.path.length ? [1, 1] : [r.path[0][0] + 1, r.path[0][1] + 1];
  const bloklar = [];
  for (let bas = 0; bas < r.aligned1.length; bas += 60) {
    const p1 = r.aligned1.slice(bas, bas + 60), p2 = r.aligned2.slice(bas, bas + 60);
    let ust = "", orta = "", alt = "";
    for (let k = 0; k < p1.length; k++) {
      const t = sutunTuru(p1[k], p2[k]), stil = `background:${ARKA_PLAN[t]}`;
      ust += `<span style="${stil}">${kac(p1[k])}</span>`;
      orta += ISARET[t];
      alt += `<span style="${stil}">${kac(p2[k])}</span>`;
    }
    const s1 = k1 + [...p1].filter((c) => c !== "-").length - 1;
    const s2 = k2 + [...p2].filter((c) => c !== "-").length - 1;
    bloklar.push(`${solHiza("1. dizi", 9)}${sag(k1, 5)} ${ust} ${s1}<br>${solHiza("", 9)}${sag("", 5)} ${orta}<br>${solHiza("2. dizi", 9)}${sag(k2, 5)} ${alt} ${s2}`);
    k1 = s1 + 1; k2 = s2 + 1;
  }
  const aciklama = [["eslesme", "|", "eşleşme"], ["uyusmazlik", ".", "uyuşmazlık"], ["bosluk", " ", "boşluk"]]
    .map(([t, i, ad]) => `<span style="background:${ARKA_PLAN[t]};padding:0 4px">${i.trim() || "&nbsp;"}</span> ${ad}`)
    .join(" &nbsp; ");
  return `<div class="hiz"><div style="white-space:pre;">${bloklar.join("<br><br>")}</div><div class="hiz-aciklama">${aciklama}</div></div>`;
}

export function hizalamaMetni(r, ad1, ad2, yontemAdi) {
  const isaret = [...r.aligned1].map((a, k) => { const b = r.aligned2[k]; return a === "-" || b === "-" ? " " : a === b ? "|" : "."; }).join("");
  const s = ["# BioDizi-Workbench", `# Yöntem: ${yontemAdi}`, `# 1. dizi: ${ad1}`, `# 2. dizi: ${ad2}`,
    `# Skor: ${sayi(r.score)}`, `# Özdeşlik: %${r.identity.toFixed(1)}`, `# Boşluk: ${r.gaps}`, ""];
  for (let bas = 0; bas < r.aligned1.length; bas += 60) {
    s.push(r.aligned1.slice(bas, bas + 60), isaret.slice(bas, bas + 60), r.aligned2.slice(bas, bas + 60), "");
  }
  return s.join("\n");
}

export function matrisCsv(r) {
  const sutunlar = ["", "-", ...r.seq2];
  const satirlar = [sutunlar.join(",")];
  r.matrix.forEach((satir, i) => satirlar.push([i === 0 ? "-" : r.seq1[i - 1], ...satir.map((v) => v.toFixed(1))].join(",")));
  return satirlar.join("\n") + "\n";
}

export const sayi = (x) => (Number.isInteger(x) ? String(x) : String(Number(x.toPrecision(6))));
