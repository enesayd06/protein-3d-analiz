import streamlit as st
import py3Dmol
from streamlit.components.v1 import html
from Bio.PDB import PDBParser, Superimposer, PDBIO

st.set_page_config(
    page_title="PDB 3D Çakıştırma ve Analiz Aracı",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 PDB Tabanlı 3D Çakıştırma ve Akıllı Fark Analiz Aracı")
st.markdown("Bu araç, normal ve mutasyona uğramış protein yapılarını çakıştırarak yapısal sapmaları analiz eder.")

st.sidebar.markdown("### 🧬 Veri Girişi")
st.sidebar.markdown("Lütfen karşılaştırılacak PDB dosyalarını yükleyin")

normal_file = st.sidebar.file_uploader("Normal Protein PDB Dosyası (.pdb)", type=["pdb"])
mutant_file = st.sidebar.file_uploader("Mutasyonlu Protein PDB Dosyası (.pdb)", type=["pdb"])

def render_single_structure(pdb_path, width=500, height = 400):
    with open(pdb_path, 'r') as f:
        pdb_string = f.read()
    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_string, "pdb")
    view.setStyle({'model': -1}, {'cartoon': {'color': 'spectrum'}})
    view.setBackgroundColor('0x0e1117')
    view.zoomTo()
    html_code = view._make_html()
    html(html_code, height=height)

def render_superimposed_structure(normal_path, mutant_path, width=800, height=500):
    with open(normal_path, 'r') as f:
        normal_str = f.read()
    with open(mutant_path, 'r') as f:
        mutant_str = f.read()        
    view = py3Dmol.view(width=width, height=height)    
    view.addModel(normal_str, "pdb")
    view.setStyle({'model':0}, {'cartoon': {'color': 'cyan'}})    
    view.addModel(mutant_str, "pdb")
    view.setStyle({'model':1}, {'cartoon': {'color': 'magenta'}})        
    view.setBackgroundColor('0x0e1117')
    view.zoomTo()    
    html_code = view._make_html()
    html(html_code, height=height)
    
def extract_pdb_stats(structure, uploaded_file):
    chains = len(list(structure.get_chains()))
    atoms = list(structure.get_atoms())
    atoms_count = len(atoms)
    residues_count = len(list(structure.get_residues()))
    
    # Header verilerinden güvenli çekme
    header = structure.header
    resolution = header.get("resolution", None)
    resolution_str = f"{resolution:.2f} Å" if resolution else "Bilinmiyor / NMR"
    
     # Deneysel yöntem
    method = header.get("structure_method", header.get("experiment_method", "Belirtilmemiş"))
    
    file_label = uploaded_file.name.split('.')[0].upper()
    
    compound_dict = header.get("compund", {})
    protein_name = "Bilinmeyen Protein"
    
    if compound_dict:
        for key, value in compound_dict.items():
            if isinstance(value, dict) and "molecule" in value:
                protein_name = value["molecule"]
                break
            elif isinstance(value, str):
                protein_name = value
                break
    
    if protein_name == "Bilinmeyen Protein" and "name" in header:
        protein_name = header["name"]  
        
    display_name = f"{file_label} ({protein_name})"
    
    # Ortalama B-Faktör (Sıcaklık Faktörü)
    if atoms:
        avg_bfactor = sum(atom.get_bfactor() for atom in atoms) / len(atoms)
    else:
        avg_bfactor = 0.0
        
    return {
        "name": display_name,
        "chains": chains,
        "atoms": atoms_count,
        "residues": residues_count,
        "resolution": resolution_str,
        "method": method,
        "avg_bfactor": f"{avg_bfactor:.2f} Å²"
    }

if normal_file is not None and mutant_file is not None:
    st.success("Dosyalar başarıyla yüklendi! BioPython ile işleniyor...")

    with open("normal_temp.pdb", "wb") as f:
            f.write(normal_file.getbuffer())
            
    with open("mutant_temp.pdb", "wb") as f:
            f.write(mutant_file.getbuffer())
        
    parser = PDBParser(QUIET=True)
    normal_structure = parser.get_structure("Normal_Protein", "normal_temp.pdb")
    mutant_structure = parser.get_structure("Mutant_Protein", "mutant_temp.pdb")
        
    norm_stats = extract_pdb_stats(normal_structure, normal_file)
    mut_stats = extract_pdb_stats(mutant_structure, mutant_file)
        
    st.markdown("---")
    st.subheader("📊 PDB Dosya Ön İnceleme Raporu")
        
    col1, col2 = st.columns(2)
    with col1:
        st.markdown(f"### 🔵 Normal Protein")
        st.info(f"**Protein Adı:** {norm_stats['name']}")
        st.metric(label="Toplam Atom Sayısı", value=norm_stats["atoms"])
        st.metric(label="Kalıntı (Amino Asit) Sayısı", value=norm_stats["residues"])
        st.metric(label="Zincir Sayısı", value=norm_stats["chains"])
        st.metric(label="Deneysel Çözünürlük = Yapının kaç Angström netlikte çözüldüğü değer", value=norm_stats["resolution"])
        st.metric(label="Ortalama B-Faktör = Atomların termal hareketliliğini/esnekliğini gösteren ortalama değer", value=norm_stats["avg_bfactor"])
        st.markdown(f"**Yöntem:** `{norm_stats['method']}`")
    with col2:
        st.markdown(f"### 🟣 Mutant Proteini")
        st.info(f"**Protein Adı:** {mut_stats['name']}")
        st.metric(label="Toplam Atom Sayısı", value=mut_stats["atoms"])
        st.metric(label="Kalıntı (Amino Asit) Sayısı", value=mut_stats["residues"])
        st.metric(label="Zincir Sayısı", value=mut_stats["chains"])
        st.metric(label="Deneysel Çözünürlük = Yapının kaç Angström netlikte çözüldüğü değer", value=mut_stats["resolution"])
        st.metric(label="Ortalama B-Faktör = Atomların termal hareketliliğini/esnekliğini gösteren ortalama değer", value=mut_stats["avg_bfactor"])
        st.markdown(f"**Yöntem:** `{mut_stats['method']}`")
            
    st.markdown("---")
    st.subheader("🌐 1. Aşama: Ham Proteinlerin 3D Ön İncelemesi")
        
    col_3d_1, col_3d_2 = st.columns(2)
    with col_3d_1:
        st.markdown(f"**Normal Protein:** {norm_stats['name']}")
        render_single_structure("normal_temp.pdb")
    with col_3d_2:
        st.markdown(f"**Mutant Proteini:** {mut_stats['name']}")
        render_single_structure("mutant_temp.pdb")
            
    st.markdown("---")
    st.subheader("⚙️ 2. Aşama: Yapısal Çakıştırma ve RMSD Analizi")
    st.markdown("İki yapının uzaysal farkını matematiksel olarak hesaplamak için aşağıdaki butona tıklayın.")
    
    if "calculated" not in st.session_state:
        st.session_state.calculated = False
        
    align_button = st.button("🔄 Otomatik Çakıştır ve RMSD Hesapla", type="primary")
    
    if align_button:
        st.session_state.calculated = True
        
    if st.session_state.calculated:
        with st.spinner("Kabsch algoritması ile çakıştırma yapılıyor..."):
            normal_atoms = [atom for atom in normal_structure.get_atoms() if atom.get_name() == 'CA']
            mutant_atoms = [atom for atom in mutant_structure.get_atoms() if atom.get_name() == 'CA']
            min_len = min(len(normal_atoms), len(mutant_atoms))
            super_imposer = Superimposer()
            super_imposer.set_atoms(normal_atoms[:min_len], mutant_atoms[:min_len])        
            super_imposer.apply(mutant_structure.get_atoms())
        
            rmsd_value = super_imposer.rms
        
            io = PDBIO()
            io.set_structure(mutant_structure)
            io.save("mutant_aligned.pdb")
                
        st.success("Çakıştırma başarıyla tamamlandı!")
        st.metric(label = "🔍 Hesaplanan RMSD (Å) = İki protein yapısı üst üste bindirildiğinde atomlar arasındaki ortalama sapmayı gösterir", value=f"{rmsd_value:.3f}Å")
      
        st.subheader("🌐 3D Yapısal Çakıştırma Görünümü")
        st.markdown("* **Mavi (Cyan):** Normal Protein | **Pembe/Kırmızı (Magenta):** Çakıştırılmış Karşılaştırma Proteini")
        
        render_superimposed_structure("normal_temp.pdb", "mutant_aligned.pdb")
        
        st.info("💡 İpucu: Fare ile 3D modelin üzerine tıklayıp döndürerek iki proteinin üst üste nasıl bindiğini inceleyebilirsin.")
        
    else:
        st.warning("Lütfen her iki pdb dosyasını da yüklediğinizden emin olun.")       

#terminale şu kodu yaz streamlit run app.py