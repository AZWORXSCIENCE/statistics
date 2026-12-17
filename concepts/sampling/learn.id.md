# Pengambilan Sampel dan Distribusi Sampling (`statistics.inference.sampling`, selaras dengan versi Inggris `0.1.0`)

## 1. Parameter Populasi, Statistik Sampel, dan Desain Sampling Acak

**Parameter populasi** ($\mu, \sigma, p$) adalah tetapan yang mencirikan seluruh populasi, sedangkan **statistik sampel** ($\bar{X}, S, \hat{P}$) dihitung dari sampel acak sehingga berubah-ubah antar-sampel. Inferensi yang sah bergantung pada **pengambilan sampel acak (probabilitas)** di mana setiap unit populasi memiliki peluang terpilih yang diketahui dan lebih besar dari nol. **Sampling Acak Sederhana (SRS)** memberi peluang sama bagi setiap kombinasi berukuran $n$; **Sampling Berstrata** membagi populasi ke dalam strata seragam lalu mengambil SRS dari tiap strata untuk **menurunkan ragam secara tajam**; **Sampling Sistematis** mengambil tiap unit ke-$k$ dari titik awal acak (rawan bias bila daftar memiliki pola periodik); dan **Sampling Klaster** memilih kelompok utuh secara acak demi efisiensi biaya lapangan, namun umumnya **memperbesar galat baku** bila anggota dalam satu klaster saling mirip.

## 2. Bias Pemilihan vs. Variabilitas Sampling dan Distribusi Sampling

**Variabilitas sampling** adalah fluktuasi acak alami antar-sampel yang mengecil seiring bertambahnya ukuran sampel $n$. Sebaliknya, **bias sampling** dan **bias pemilihan** (misalnya *convenience sampling* atau ketiadaan cakupan sebagian populasi) adalah kesalahan sistematis yang **tidak hilang meski $n$ diperbesar**.

Bedakan dengan tajam antara **distribusi pengamatan individual ($X_i$)** yang simpangan bakunya $\sigma$ tetap bagi populasi, dan **distribusi sampling statistik ($\bar{X}$)** yang simpangan bakunya disebut **galat baku (*standard error*, SE)**:
$$\mathrm{SE}(\bar{X}) = \frac{\sigma}{\sqrt{n}} \quad (\text{i.i.d. / dengan pengembalian}), \qquad \mathrm{SE}_{\mathrm{WOR}}(\bar{X}) = \frac{\sigma}{\sqrt{n}}\sqrt{\frac{N - n}{N - 1}} \quad (\text{tanpa pengembalian}).$$
Faktor $\sqrt{(N-n)/(N-1)}$ adalah **koreksi populasi hingga (FPC)** yang mendekati 1 saat $n/N \le 0{,}05$ dan bernilai 0 saat sensus ($n = N$). Memperkecil SE menjadi separuhnya menuntut ukuran sampel $4\times$ lebih besar.

## 3. Hukum Bilangan Besar (LLN), Teorema Limit Pusat (CLT), dan Demonstrasi Terhitung

**Hukum Bilangan Besar (LLN)** menyatakan bahwa rata-rata sampel $\bar{X}_n$ dari sampel i.i.d. bermean hingga konvergen menuju $\mu$ saat $n \to \infty$. **Teorema Limit Pusat (CLT)** menyatakan bahwa jika ragam populasi hingga ($0 < \sigma^2 < \infty$), maka $Z_n = (\bar{X}_n - \mu)/(\sigma/\sqrt{n})$ mendekati **Normal Baku $\mathcal{N}(0, 1)$** saat $n$ membesar, meskipun distribusi asal data menceng. Jika populasi asal sudah Normal, hasil ini **eksak** untuk semua $n \ge 1$; jika tidak, CLT merupakan **hampiran asimtotik**.

Pada populasi sintetis **120 petak ekologi** ($\mu = 35{,}0892$, $\sigma = 13{,}0105$, 3 strata 40 petak) untuk $n = 24$ tanpa pengembalian, galat baku eksak SRS adalah 2,3853, sedangkan sampling berstrata proporsional menurunkannya sebesar 72,4% menjadi 0,6577 (dikonfirmasi 2.000 simulasi: 2,3604 vs. 0,6604). Sebaliknya, sampel bias dataran rendah memberi rata-rata 20,0275 (bias −15,0617). Pada distribusi Eksponensial($\text{laju} = 0{,}5$; $\mu = 2{,}0, \sigma = 2{,}0$, kemencengan 2,0), lintasan LLN (`seed = 2026`) bergerak dari 0,2537 ($n=1$) ke 1,9629 ($n=5.000$), sedangkan 4.000 simulasi CLT (`seed = 42`) menunjukkan SE dan kemencengan $\bar{X}_n$ meluruh mengikuti $2/\sqrt{n}$ dari $n=1$ hingga $n=64$. Ingat keterbatasannya: LLN dan CLT gagal untuk distribusi beragam tak hingga (seperti Cauchy), dan rumus $\sigma/\sqrt{n}$ keliru bila data saling berkorelasi (autokorelasi deret waktu atau klaster homogen).
