# 🧬 PDB Tabanlı 3D Protein Çakıştırma ve Analiz Aracı

Bu proje, Protein Data Bank (`.pdb`) formatındaki iki protein yapısını (örneğin referans/normal ve mutant ya da farklı konformasyonlardaki yapıları) 3 boyutlu uzayda üst üste çakıştırarak yapısal sapmaları ve dizi farklarını analiz eden etkileşimli bir biyoinformatik web uygulamasıdır.

> 📌 **Geliştirme Durumu:** Proje aktif olarak geliştirilmektedir. Her aşamaya ait dondurulmuş sürümlere ve detaylı değişiklik notlarına sağdaki **[Releases](../../releases)** bölümünden ulaşabilirsiniz.

## ✨ Temel Özellikler
- **Yapısal Ön İnceleme:** Yüklenen PDB dosyalarının çözünürlük, B-faktör, zincir, ligand, su ve NMR model bilgilerini otomatik özetler.
- **Çoklu Zincir ve Heteroatom Filtreleme:** İstenen protein zincirlerini seçme, kristalografik su moleküllerini temizleme ve ligand/iyonları görünümde tutma veya çıkarma imkânı sunar.
- **3D Çakıştırma ve Sapma Analizi:** Kabsch algoritması (Biopython `Superimposer`) ile Cα atomlarını üst üste bindirerek global/zincir bazlı **RMSD (Å)**, dizi özdeşliği ve mutasyon farklarını hesaplar.
- **Etkileşimli 3D Görselleştirme:** `py3Dmol` ile protein omurgasını, bağlı ligandları ve üst üste çakıştırılmış iki yapıyı tarayıcı üzerinde etkileşimli olarak inceler.
- **Örnek Veri Seti:** Depo içindeki `data/` klasöründe test amaçlı hazır hemoglobin, T4 lizozim, insülin ve glukagon PDB çiftleri yer alır.

## 🗺️ Geliştirme Yol Haritası
- [x] **v1.0 (Vize):** Temel PDB yükleme, tek zincir 3D çakıştırma ve RMSD analizi
- [x] **v1.1 (Konu 1):** Çoklu zincir eşleştirme, heteroatom/su filtreleme ve eğitimsel arayüz
- [ ] **v1.2 (Konu 2):** TM-score yapısal benzerlik metriği
- [ ] **v1.3 (Konu 3):** PDF / Word analiz raporu dışa aktarma
- [ ] **v1.4 (Konu 4):** Çoklu PDB dosyalarıyla toplu analiz (batch processing)

## 🛠️ Kullanılan Teknolojiler
- **Python**, **Streamlit** (Web arayüzü)
- **Biopython** (PDB ayrıştırma ve 3D çakıştırma)
- **py3Dmol** (Etkileşimli 3D moleküler görselleştirme)
- **NumPy** & **Pandas** (Sayısal hesaplamalar ve tablo çıktıları)

## 🚀 Kurulum ve Çalıştırma

```bash
git clone [https://github.com/enesayd06/protein-3d-analiz.git](https://github.com/enesayd06/protein-3d-analiz.git)
cd protein-3d-analiz
pip install -r requirements.txt
streamlit run app.py