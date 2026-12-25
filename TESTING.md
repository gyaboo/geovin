# Panduan untuk penguji

Terima kasih sudah mau mencoba Openhole. Tidak perlu mengerjakan semuanya. Pilih satu bagian, lalu laporkan apa pun yang rusak, salah, atau membingungkan.

## Memasang

1. Unduh `Openhole-v0.3.0-windows.zip` dari halaman [Releases](../../releases/latest).
2. Klik kanan zip itu, pilih **Extract All**. Jangan jalankan dari dalam zip.
3. Buka folder `Openhole`, lalu klik dua kali `Openhole.exe`.

Windows mungkin menampilkan "Windows protected your PC", karena program ini belum punya tanda tangan digital berbayar. Kalau kamu mengunduhnya dari halaman Releases di atas, pilih **More info**, lalu **Run anyway**. Kalau ragu, kodenya bisa dibaca di sini dan dibangun sendiri dengan `desktop/build.ps1`.

Perlu Windows 10 atau 11 (64-bit) dan layar laptop. Di Mac atau Linux, unduh kodenya (**Code > Download ZIP**) lalu buka `index.html` di Chrome atau Edge.

Cara pakainya ada di [panduan pengguna](manual/Openhole_Panduan_Pengguna_v1.pdf) (PDF, 47 halaman). Bab 2 cukup untuk mulai.

## Pilih satu bagian

### A. Coba biasa (sekitar 20 menit)

Kerjakan latihan 2.1 di panduan tanpa bertanya ke siapa pun. Catat setiap kali kamu berhenti karena bingung. Itu laporan yang sangat berguna.

### B. Cari kerusakan

- Buka berkas LAS, Excel, atau CSV milikmu sendiri. Berkas yang aneh lebih baik.
- Isi angka yang tidak masuk akal: nol, negatif, kosong, puncak zona di bawah dasarnya.
- Simpan proyek, tutup, buka lagi. Apakah semuanya kembali?
- Tekan **Undo** berkali-kali setelah banyak perubahan.
- Pakai di laptop dengan RAM kecil atau layar kecil. Buka model 3D dan putar.

### C. Validasi teknis

Bagian ini paling dibutuhkan. Hitungan log baru dibandingkan dengan LithoQuant pada **satu** sumur dan **satu** cara hitung (Vsh linear, densitas dan neutron, Archie). Yang di bawah belum pernah dibandingkan dengan software lain:

- [ ] Vsh Larionov, Clavier, Steiber, serta neutron dan densitas
- [ ] Porositas sonic (Wyllie, Raymer) dan rumus untuk gas
- [ ] Sw Simandoux dan Indonesia
- [ ] Permeabilitas Timur dan Tixier
- [ ] TVD dari survei lintasan (minimum curvature)
- [ ] Well tie pada data asli
- [ ] Peta kedalaman, closure, dan volume di Petrel atau software lain
- [ ] Kriging, SGS, dan SIS terhadap GSLIB, Petrel, atau tNavigator
- [ ] Berkas GRDECL dan ZMAP+ dibuka di Petrel atau tNavigator

Kotak **Worked at** di tiap halaman menunjukkan hitungan satu kedalaman, jadi bisa langsung dicek dengan kalkulator. Titik awal untuk memastikan programmu sama dengan punya kami, sumur contoh 35/9-7 tanpa mengubah apa pun:

| Besaran | Nilai |
|---|---|
| Net pay seluruh sumur | 49,4 m |
| Rata-rata porositas dan Sw di pay | 17% dan 29% |
| Di 2.647,9 m: Vsh, PHIE, Sw | 0,125, 0,181, 0,078 |

Rw di sumur itu masih tebakan, jadi angka di atas hanya untuk mencocokkan program, bukan tafsiran yang benar.

### D. Lomba kecil

Buka **Seismic > Practice**, pilih **Standard** dan nomor lapangan yang sama dengan temanmu. Kerjakan sendiri-sendiri, lalu bandingkan nilainya.

## Melaporkan

Buka [Issues > New issue](../../issues/new/choose) dan pilih formulirnya. Satu laporan untuk satu masalah. Perlu akun GitHub gratis.

**Jangan unggah data rahasia atau data kuliah dan perusahaan yang bukan milikmu.** Halaman Issues bisa dilihat semua orang. Kalau masalahnya hanya muncul di data seperti itu, ceritakan bentuk berkasnya saja, misalnya nama kolom dan satuannya.

Sebelum melapor, lihat [batasan yang sudah diketahui](README.md#limits).
