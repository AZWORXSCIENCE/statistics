# Distribusi Peluang (`statistics.probability.distributions`, selaras dengan versi Inggris `0.1.0`)

## 1. Peubah Acak, Dukungan, PMF, PDF, dan CDF

Jika statistika deskriptif meringkas data yang telah diamati, maka **teori peluang** menyediakan model matematis untuk menjelaskan bagaimana hasil acak dihasilkan. **Peubah acak** (*random variable*) $X$ adalah fungsi yang memetakan setiap hasil ruang sampel ke bilangan real, dengan himpunan nilai yang mungkin disebut **dukungan** (*support*).

**Peubah acak diskrit** mengambil nilai terbilang (seperti $0, 1, 2, \dots$) dan diatur oleh **Fungsi Massa Peluang (PMF)** $p_X(x) = P(X = x) \ge 0$ yang memenuhi syarat normalisasi $\sum_x p_X(x) = 1$. **Peubah acak kontinu** mengambil nilai pada selang real dan diatur oleh **Fungsi Kepadatan Peluang (PDF)** $f_X(x) \ge 0$ dengan $\int_{-\infty}^{\infty} f_X(x)\,dx = 1$, di mana peluang selalu berupa **luas di bawah kurva** $P(a \le X \le b) = \int_a^b f_X(x)\,dx$. Karena $f_X(x)$ adalah *kepadatan*, nilainya boleh lebih besar dari 1 dan peluang di satu titik tunggal selalu nol ($P(X = x) = 0$). Baik diskrit maupun kontinu sama-sama memiliki **Fungsi Distribusi Kumulatif (CDF)** $F_X(x) = P(X \le x)$ yang tak-turun dari 0 ke 1. **Nilai harapan** $E[X]$ menyatakan rata-rata teoretis jangka panjang, sedangkan **ragam** $\operatorname{Var}(X) = E[(X - \mu)^2] = E[X^2] - (E[X])^2$ mengukur sebaran teoretisnya.

## 2. Enam Distribusi Peluang Fundamental

| Distribusi | Parameter & Dukungan | Rumus PMF / PDF | Rata-Rata & Ragam | Syarat Utama & Keterbatasan |
| :--- | :--- | :--- | :--- | :--- |
| **Bernoulli**($p$) | $p \in [0, 1]$; $\{0, 1\}$ | $p^k(1-p)^{1-k}$ | $p$ ; $p(1-p)$ | Satu percobaan biner; degenerasi saat $p = 0$ atau $p = 1$. |
| **Binomial**($n, p$) | $n \in \mathbb{Z}_{\ge 0}, p \in [0,1]$; $\{0,\dots,n\}$ | $\binom{n}{k}p^k(1-p)^{n-k}$ | $np$ ; $np(1-p)$ | $n$ tetap, percobaan independen, $p$ konstan; tidak tepat tanpa pengembalian pada populasi kecil. |
| **Poisson**($\lambda$) | $\lambda > 0$; $\{0, 1, 2, \dots\}$ | $\lambda^k e^{-\lambda}/k!$ | $\lambda$ ; $\lambda$ | Kejadian acak independen berlaju konstan; gagal jika ragam melebihi rata-rata (*overdispersion*). |
| **Uniform**($a, b$) | $a < b$; $[a, b]$ | $\frac{1}{b-a}$ | $\frac{a+b}{2}$ ; $\frac{(b-a)^2}{12}$ | Kepadatan merata pada selang hingga; tidak cocok untuk data memusat. |
| **Normal**($\mu, \sigma^2$) | $\mu \in \mathbb{R}, \sigma > 0$; $(-\infty, \infty)$ | $\frac{1}{\sigma\sqrt{2\pi}}e^{-\frac{(x-\mu)^2}{2\sigma^2}}$ | $\mu$ ; $\sigma^2$ | Kurva lonceng simetris; dukungan tak terbatas dan kurang sesuai bagi data menceng/berekor berat. |
| **Normal Baku** | $\mu = 0, \sigma = 1$; $(-\infty, \infty)$ | $\phi(z) = \frac{1}{\sqrt{2\pi}}e^{-z^2/2}$ | $0$ ; $1$ | Hasil pembakuan $Z = (X-\mu)/\sigma$; CDF $\Phi(z)$ dihitung numerik lewat `erfc`. |

Melalui pembakuan skor-$z$, setiap $X \sim \mathcal{N}(\mu, \sigma^2)$ dipetakan ke $\mathcal{N}(0, 1)$ dengan $P(X \le x) = \Phi((x-\mu)/\sigma)$; sekitar 68,27% luas berada dalam $\mu \pm 1\sigma$ dan 95,45% dalam $\mu \pm 2\sigma$.

## 3. Contoh Ilmiah Netral dan Miskonsepsi Umum

Pada contoh **transmisi paket sensor** Bernoulli($p = 0{,}85$), nilai harapan 0,85, ragam 0,1275, dan simpangan baku 0,3571. Pada **uji perkecambahan benih** Binomial($n = 12, p = 0{,}25$), nilai harapan 3,0, ragam 2,25, SD 1,5, $P(X = 3) \approx 0{,}258104$, $P(X \le 3) \approx 0{,}648779$, dan $P(X \ge 5) \approx 0{,}157644$. Pada **cacah foton latar** Poisson($\lambda = 4{,}0$), $E[X] = \operatorname{Var}(X) = 4{,}0$, $P(X = 4) \approx 0{,}195367$, $P(X \le 2) \approx 0{,}238103$, dan $P(X \ge 7) \approx 0{,}110674$; nilai ini amat dekat dengan $\mathrm{Binomial}(1000;\; 0{,}004)$ yang menghasilkan $P(X=4) \approx 0{,}195759$ (selisih `0,000392`). Pada **jendela kuantisasi** Uniform($2{,}0;\; 10{,}0$), $f(5) = 0{,}125$, $P(3 \le X \le 7) = 0{,}5$, $E[X] = 6{,}0$, dan ragam 5,3333. Pada **pembacaan timbangan analitik** Normal(50,0 g; 4,0² g²), nilai 56,0 g berpadanan dengan $z = 1{,}5$ dan $P(X \le 56) \approx 0{,}933193$.

Hindari empat kekeliruan umum: jangan menafsirkan nilai PDF $f(x)$ sebagai peluang titik; jangan berasumsi semua data pengamatan bersifat Normal; jangan memaksakan distribusi Poisson saat ragam sampel jauh melebihi rata-rata; dan selalu bedakan histogram empiris sampel dari distribusi peluang teoretis populasi.
