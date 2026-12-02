1. Bugüne Kadar Projede Ne Yaptık?

Projenin vize raporu kısmına kadar olan ilk yarısında, aşağıdaki temel modüller ve işlevler başarıyla
geliştirilmiş ve test edilmiştir:
- Web Arayüzü ve Veri Yükleme: Kullanıcıların bilgisayarlarındaki normal ve mutant (farklı) PDB
dosyalarını Streamlit kütüphanesi sayesinde kolayca yükleyebilecekleri bir yan panel (sidebar) yapısı
tasarlanmıştır. Sade ve işlevsel bir tasarım ile kullanım kolaylığı hedeflenmiştir.
- PDB Header Analizi ve İstatistik Çıkarma: Yüklenen PDB dosyalarının başlık verileri BioPython
altyapısı kullanılarak detaylıca taranmış ve şu istatistikler arayüze kazandırılmıştır:
o Dosya ismi ve içeriğe göre proteinin resmi adı,
o Toplam atom ve amino asit sayısı ile zincir yapısı,
o Deneysel çözünürlük değeri (Ångström cinsinden netlik derecesi),
o Ortalama B-faktörü (atomların termal hareketliliğini/esnekliğini gösteren değer),
o Yapının çözümünde kullanılan deneysel yöntem.
- 3D Görselleştirme: Proteinlerin istatistiksel analizleri yapıldıktan sonra, py3Dmol kütüphanesi
entegre edilerek normal ve mutant proteinlerin 3D modelleri oluşturulmuştur. Bu sayede yapılar
tarayıcı üzerinde dinamik olarak döndürülebilir ve yakınlaştırılarak incelenebilir hale getirilmiştir.
- İki Proteinin Çakıştırılması (Superimposition) ve RMSD Analizi: BioPython altyapısı
kullanılarak iki farklı protein yapısının alfa karbon (C𝛼) atomları uzaysal olarak hizalanmış, optimal
matris dönüşümleri uygulanmış ve Kabsch algoritması vasıtasıyla iki yapı arasındaki ortalama
sapmayı gösteren RMSD (Root Mean Square Deviation) değeri anlık olarak hesaplanmıştır. RMSD
analizi yapıldıktan sonra çakıştırma işleminin nasıl görüldüğünü gösteren ayrı bir 3D modeli
oluşturulmuştur. Çakıştırılan proteinlerin 3D ortamda nasıl üst üste gelip çakıştığı bu ortamda daha
kolay incelenebilir ve anlaşılabilir hale gelmiştir.
- Durum Yönetimi ve Optimizasyon: Streamlit sayfa yenilemelerinde (rerun) yaşanabilecek veri
kayıplarını önlemek adına durum yönetimi yapılandırılmış ve uzun protein açıklamaları kullanıcı
dostu olacak şekilde sadeleştirilmiştir.

2. Bugüne Kadar Proje İçin Neyi Yapmadık?
   
Projenin bu vize aşamasında temel modüllerin kusursuz çalışması hedeflenmiştir. Projenin mevcut
sınırları gereği aşağıdaki özellikler bilinçli olarak kapsam dışı bırakılmış ve final dönemine ertelenmiştir:
- Çoklu Zincir ve Heteroatom Filtrelemesi:
- Gelişmiş Skorlama Metrikleri (TM-score):
- Raporlama ve Dışa Aktarma:
- Toplu (Batch) İşlem Desteği:
  
4. Bugüne Kadar Projede Karşılaştığımız Sorunlar ve Çözümleri
   
Proje geliştirme sürecinde karşılaşılan teknik zorluklar ve uygulanan mühendislik çözümleri şunlardır:
- Sorun: PDB veritabanından çekilen bazı protein çiftlerinde (örneğin normal ve mutant hemoglobin
yapıları: 2HHB ve 4HHB), resmi başlık kayıtlarının (COMPND) aynı olması nedeniyle arayüzde
proteinlerin birbirinden ayırt edilememesi.
Çözüm: BioPython üst veri yapısının güvenli bir şekilde taranması ve dosya adlarının (uzantısız
PDB kodları) başlık bilgisiyle dinamik olarak harmanlanması sağlanarak her iki yapının arayüzde net
bir şekilde ayrışması sağlandı.
- Sorun: PDB dosyalarının içerisindeki binlerce atom ve koordinat verisinin anlık olarak işlenmesi
sırasında Streamlit arayüzünün gereksiz yeniden yükleme döngülerine girmesi.
Çözüm: Veri işleme ve istatistik çıkarma süreçleri optimize edilerek performans artırıldı ve arayüzün
akıcı çalışması sağlandı.
- Sorun: Tarayıcı tabanlı 3D görselleştirme kütüphanesinin (py3Dmol) Streamlit bileşenleriyle
uyumlu çalıştırılması ve çakıştırılmış yapıların arayüzde doğru üst üste bindirilememesi.
Çözüm: HTML bileşen wrapper yapısı kullanılarak 3D modellerin tarayıcı üzerinde hatasız ve
donanım hızlandırmalı olarak gösterilmesi sağlandı.
