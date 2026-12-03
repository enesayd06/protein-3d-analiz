import io
import os

import numpy as np
import pandas as pd
import py3Dmol
import streamlit as st
from streamlit.components.v1 import html
from Bio.PDB import PDBIO, PDBParser, Select, Superimposer
from Bio.PDB.Polypeptide import is_aa

st.set_page_config(
    page_title="PDB 3D Çakıştırma ve Analiz Aracı",
    page_icon="🧬",
    layout="wide",
)

st.title("🧬 PDB Tabanlı 3D Çakıştırma ve Akıllı Fark Analiz Aracı")
st.markdown(
    "Bu araç, referans (normal) ve karşılaştırılacak (mutant veya farklı durumdaki) protein yapılarını "
    "3 boyutlu uzayda üst üste çakıştırarak yapısal sapmaları ve zincir bazlı değişimleri analiz eder."
)

# Eğitimsel Temel Kavramlar Rehberi
with st.expander("📘 İlk Kez Kullananlar İçin: Temel Kavramlar Rehberi", expanded=False):
    g1, g2 = st.columns(2)
    with g1:
        st.markdown(
            """
            * **PDB Dosyası Nedir?** Proteinlerin deneysel yöntemlerle (X-ışını kristalografisi, Cryo-EM, NMR) belirlenmiş 3 boyutlu atom koordinatlarını saklayan standart veri formatıdır.
            * **Protein Zinciri (A, B, C, D...):** Birçok protein tek bir parçadan değil, bir araya gelmiş alt birimlerden (zincirlerden) oluşur. Örneğin hemoglobin 4 ayrı polipeptit zincirinden meydana gelir.
            """
        )
    with g2:
        st.markdown(
            """
            * **Su ve Ligand (Heteroatom) Neden Filtrelenir?** PDB dosyalarında protein omurgasının yanında kristalografik su molekülleri (`HOH`) ve proteine bağlanan küçük moleküller/iyonlar (`HEM`, `OXY`, `ZN`, `CL` vb.) yer alır. Saf protein iskeletini kıyaslamak için su molekülleri varsayılan olarak gizlenir.
            * **RMSD (Å) Ne Anlama Gelir?** İki protein yapısı üst üste bindirildiğinde karşılık gelen atomlar arasındaki ortalama mesafe sapmasıdır. Değer `0 Å`'a yaklaştıkça yapılar birbirine daha çok benzer.
            """
        )

WATER_NAMES = ["HOH", "WAT", "H2O", "DOD"]


# =====================================================================
# Kalıntı sınıflandırma ve filtreleme
# =====================================================================
def residue_type(residue):
    """Kalıntıyı 'polymer', 'modified', 'water' veya 'ligand' olarak sınıflandırır."""
    hetflag = residue.id[0]
    resname = residue.get_resname().strip()
    if hetflag == "W" or resname in WATER_NAMES:
        return "water"
    if hetflag == " ":
        return "polymer"            # Standart amino asit / nükleotit (ATOM kaydı)
    if is_aa(residue, standard=False):
        return "modified"           # MSE, SEP, TPO gibi modifiye amino asitler
    return "ligand"                 # Ligand, iyon, kofaktör vb. (HETATM kaydı)


def is_alignable(residue):
    """Çakıştırmaya uygun kalıntı: zincire ait amino asit ve Cα atomu var.
    (Kalsiyum iyonu da 'CA' adını taşır; ligand olduğu için burada elenir.)"""
    return residue_type(residue) in ("polymer", "modified") and "CA" in residue


class StructureFilter(Select):
    """PDBIO için çoklu zincir ve heteroatom filtresi."""

    def __init__(self, model_id, chains, keep_water, keep_ligands):
        self.model_id = model_id
        self.chains = list(chains)
        self.keep_water = keep_water
        self.keep_ligands = set(keep_ligands)

    def accept_model(self, model):
        return model.id == self.model_id  # NMR dosyalarında yalnızca ilk model alınır

    def accept_chain(self, chain):
        return chain.id in self.chains

    def accept_residue(self, residue):
        kind = residue_type(residue)
        if kind == "water":
            return self.keep_water
        if kind == "ligand":
            return residue.get_resname().strip() in self.keep_ligands
        return True


def parse_pdb(name, pdb_text):
    return PDBParser(QUIET=True).get_structure(name, io.StringIO(pdb_text))


def to_pdb_string(structure, selector=None):
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    buffer = io.StringIO()
    pdb_io.save(buffer, select=selector or Select())
    return buffer.getvalue()


def get_inventory(structure):
    """İlk modeldeki zincirleri, ligand gruplarını ve su molekülü sayısını çıkarır."""
    model = structure.get_list()[0]
    chains, ligands, water = {}, {}, 0
    for chain in model:
        polymer_count = 0
        for res in chain:
            kind = residue_type(res)
            if kind in ("polymer", "modified"):
                polymer_count += 1
            elif kind == "water":
                water += 1
            else:
                name = res.get_resname().strip()
                ligands[name] = ligands.get(name, 0) + 1
        chains[chain.id] = polymer_count
    return {"model_id": model.id, "chains": chains, "ligands": ligands, "water": water}


def chain_label(chain_id):
    return chain_id.strip() or "?"


def format_title_text(text):
    text = (text or "").strip()
    if not text:
        return ""
    return text[0].upper() + text[1:] if text.islower() else text


def format_scientific_name(text):
    """Bilimsel organizma adlarını (örn. Homo sapiens, Enterobacteria phage T4) düzgün biçimlendirir."""
    text = (text or "").strip()
    if not text:
        return ""
    words = text.split()
    formatted = []
    for idx, word in enumerate(words):
        if any(ch.isdigit() for ch in word):
            formatted.append(word.upper())
        elif idx == 0:
            formatted.append(word.capitalize())
        else:
            formatted.append(word.lower())
    return " ".join(formatted)


def format_ligand_summary(ligand_dict):
    """Ligand sözlüğünü adetleriyle birlikte okunaklı metne çevirir."""
    if not ligand_dict:
        return "Yok"
    return ", ".join(f"{name} ({ligand_dict[name]})" for name in sorted(ligand_dict))


# =====================================================================
# Eğitimsel yorumlama yardımcıları
# =====================================================================
def interpret_resolution(resolution):
    if resolution is None:
        return "NMR / Çözünürlük kaydı yok"
    if resolution < 2.0:
        return "Yüksek netlik (< 2.0 Å)"
    if resolution <= 3.0:
        return "Orta-iyi netlik (2.0–3.0 Å)"
    return "Düşük çözünürlük (> 3.0 Å)"


def interpret_bfactor(avg_bfactor):
    if avg_bfactor <= 0:
        return "B-faktör verisi yok"
    if avg_bfactor < 30.0:
        return "Düşük hareketlilik / kararlı"
    if avg_bfactor <= 50.0:
        return "Orta düzeyde esneklik"
    return "Yüksek esneklik / hareketli"


def interpret_rmsd(rmsd_value):
    if rmsd_value < 1.0:
        return (
            "success",
            f"Çok Düşük Sapma ({rmsd_value:.3f} Å): İki protein omurgası neredeyse özdeştir; "
            "genel 3 boyutlu katlanma korunmuştur.",
        )
    if rmsd_value <= 2.5:
        return (
            "info",
            f"Orta Düzey Konformasyonel Değişim ({rmsd_value:.3f} Å): Ana iskelet korunmakla birlikte "
            "bölgesel biçim farklılıkları (örneğin oksijen/ligand bağlanması veya mutasyon etkisi) mevcuttur.",
        )
    return (
        "warning",
        f"Yüksek Yapısal Sapma ({rmsd_value:.3f} Å): İki yapı arasında belirgin üç boyutlu "
        "konformasyon veya alt birim (kuaterner) kayması bulunmaktadır.",
    )


# =====================================================================
# Sol menü (Sidebar) kontrolleri
# =====================================================================
st.sidebar.markdown("### 1️⃣ PDB Dosyalarını Yükleyin")
st.sidebar.caption("Karşılaştırmak istediğiniz iki protein yapısını (.pdb) seçin.")

normal_file = st.sidebar.file_uploader("🔵 Referans (Normal) Protein (.pdb)", type=["pdb"])
mutant_file = st.sidebar.file_uploader("🟣 Karşılaştırma (Mutant) Proteini (.pdb)", type=["pdb"])


def filter_controls(title, key, inv):
    """Sidebar'da bir yapı için sadeleştirilmiş zincir ve heteroatom filtrelerini çizer."""
    st.sidebar.markdown(f"#### {title}")
    chains = inv["chains"]
    chain_ids = list(chains)
    default_chains = [c for c in chain_ids if chains[c] > 0] or chain_ids

    selected_chains = st.sidebar.multiselect(
        "Analize dahil edilecek zincirler",
        options=chain_ids,
        default=default_chains,
        format_func=lambda c: f"Zincir {chain_label(c)} ({chains[c]} amino asit)",
        key=f"{key}_chains",
        help="Yalnızca seçtiğiniz protein zincirleri 3D görünüme ve hesaplamalara dahil edilir.",
    )

    if inv["water"] > 0:
        remove_water = st.sidebar.checkbox(
            f"💧 Su moleküllerini gizle ({inv['water']} adet)",
            value=True,
            key=f"{key}_water",
            help="Kristalografik su molekülleri protein omurgasına ait değildir; "
                 "sapma hesabını etkilememesi için varsayılan olarak çıkarılır.",
        )
    else:
        remove_water = False
        st.sidebar.caption("💧 Bu yapıda su molekülü bulunmuyor.")

    ligands = inv["ligands"]
    if ligands:
        ligand_names = sorted(ligands)
        keep_ligands = st.sidebar.multiselect(
            "💊 Görünümde tutulacak ligand / iyonlar",
            options=ligand_names,
            default=ligand_names,
            format_func=lambda r: f"{r} ({ligands[r]} adet)",
            key=f"{key}_ligands",
            help="Heme grubu, oksijen veya iyon gibi küçük molekülleri yapıda tutabilir ya da listeden çıkarabilirsiniz.",
        )
    else:
        keep_ligands = []
        st.sidebar.caption("ℹ️ Bu yapıda ek ligand veya iyon bulunmuyor.")

    selector = StructureFilter(inv["model_id"], selected_chains, not remove_water, keep_ligands)
    return selector, remove_water, tuple(sorted(selected_chains)), tuple(sorted(keep_ligands))


# =====================================================================
# 3D görselleştirme
# =====================================================================
def style_model(view, idx, cartoon_color, carbon_scheme):
    cartoon = {"color": "spectrum"} if cartoon_color == "spectrum" else {"color": cartoon_color}
    view.setStyle({"model": idx}, {"cartoon": cartoon})
    # Çok atomlu ligandlar top-çubuk, tek atomlu iyonlar (ZN, CL, PO4 vb.) net küre olarak çizilir
    view.addStyle(
        {"model": idx, "hetflag": True, "not": {"resn": WATER_NAMES}},
        {
            "stick": {"colorscheme": carbon_scheme, "radius": 0.2},
            "sphere": {"colorscheme": carbon_scheme, "scale": 0.35},
        },
    )
    view.addStyle(
        {"model": idx, "resn": WATER_NAMES},
        {"sphere": {"radius": 0.3, "color": "red"}},
    )


def render_single_structure(pdb_string, width=500, height=400):
    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_string, "pdb")
    style_model(view, 0, "spectrum", "greenCarbon")
    view.setBackgroundColor("0x0e1117")
    view.zoomTo()
    html(view._make_html(), height=height + 15)


def render_superimposed_structure(normal_str, mutant_str, width=800, height=500):
    view = py3Dmol.view(width=width, height=height)
    view.addModel(normal_str, "pdb")
    style_model(view, 0, "cyan", "cyanCarbon")
    view.addModel(mutant_str, "pdb")
    style_model(view, 1, "magenta", "magentaCarbon")
    view.setBackgroundColor("0x0e1117")
    view.zoomTo()
    html(view._make_html(), height=height + 15)


# =====================================================================
# İstatistik ve sunum özeti çıkarma
# =====================================================================
def extract_pdb_stats(raw_structure, raw_inv, filtered_structure, file_name, water_removed):
    header = raw_structure.header

    resolution = header.get("resolution", None)
    resolution_str = f"{resolution:.2f} Å" if resolution else "NMR / Yok"
    resolution_note = interpret_resolution(resolution)

    method = header.get("structure_method", header.get("experiment_method", "Belirtilmemiş"))
    bio_class = (header.get("head") or "").strip().upper()

    organism = ""
    source_dict = header.get("source", {})
    if isinstance(source_dict, dict):
        for val in source_dict.values():
            if isinstance(val, dict):
                sci = format_scientific_name(val.get("organism_scientific", ""))
                common = val.get("organism_common", "").strip().title()
                if sci:
                    organism = f"{sci} ({common})" if common else sci
                    break

    file_label = os.path.splitext(file_name)[0].upper()
    molecules = []
    compound_dict = header.get("compound", {})
    if isinstance(compound_dict, dict):
        for value in compound_dict.values():
            mol = ""
            if isinstance(value, dict) and "molecule" in value:
                mol = format_title_text(value["molecule"])
            elif isinstance(value, str):
                mol = format_title_text(value)
            if mol and mol not in molecules:
                molecules.append(mol)

    if molecules:
        protein_name = " / ".join(molecules)
    elif header.get("name"):
        protein_name = format_title_text(header["name"])
    else:
        protein_name = "Bilinmeyen Protein"

    inv = get_inventory(filtered_structure)
    atoms = list(filtered_structure.get_atoms())
    raw_atoms = sum(1 for _ in raw_structure.get_list()[0].get_atoms())
    hydrogen_count = sum(1 for a in atoms if (a.element or "").strip().upper() in ("H", "D"))
    avg_bfactor = sum(a.get_bfactor() for a in atoms) / len(atoms) if atoms else 0.0

    chain_ids_str = ", ".join(chain_label(c) for c in inv["chains"])
    ligand_summary = format_ligand_summary(inv["ligands"])

    return {
        "name": f"{file_label} ({protein_name})",
        "bio_class": bio_class,
        "organism": organism,
        "model_count": len(raw_structure),
        "chains": len(inv["chains"]),
        "chain_ids": chain_ids_str,
        "atoms": len(atoms),
        "removed_atoms": raw_atoms - len(atoms),
        "hydrogen_count": hydrogen_count,
        "residues": sum(inv["chains"].values()),
        "ligands": sum(inv["ligands"].values()),
        "ligand_summary": ligand_summary,
        "ligand_dict": inv["ligands"],
        "water": inv["water"],
        "raw_water": raw_inv["water"],
        "water_removed": water_removed,
        "resolution": resolution_str,
        "resolution_note": resolution_note,
        "method": method,
        "avg_bfactor": f"{avg_bfactor:.2f} Å²",
        "bfactor_note": interpret_bfactor(avg_bfactor),
    }


def build_quick_comparison(norm_stats, mut_stats):
    """İki yapı arasındaki temel farkları tek cümlelik sunum özeti olarak üretir."""
    parts = []
    if norm_stats["chains"] == mut_stats["chains"] and norm_stats["chain_ids"] == mut_stats["chain_ids"]:
        parts.append(f"Her iki yapı da **{norm_stats['chains']} zincir** ({norm_stats['chain_ids']}) içeriyor")
    elif norm_stats["chains"] == mut_stats["chains"]:
        parts.append(
            f"Her iki yapı da **{norm_stats['chains']} zincir** içeriyor "
            f"(Referans: `{norm_stats['chain_ids']}` | Karşılaştırma: `{mut_stats['chain_ids']}`)"
        )
    else:
        parts.append(
            f"Referans yapı **{norm_stats['chains']} zincir** ({norm_stats['chain_ids']}), "
            f"karşılaştırma yapısı **{mut_stats['chains']} zincir** ({mut_stats['chain_ids']}) içeriyor"
        )

    if norm_stats["residues"] == mut_stats["residues"]:
        parts.append(f"toplam **{norm_stats['residues']} amino asit** uzunluğu eşit")
    else:
        parts.append(
            f"amino asit sayıları **{norm_stats['residues']}** ve **{mut_stats['residues']}** olarak farklı"
        )

    if norm_stats["ligand_dict"] != mut_stats["ligand_dict"]:
        parts.append(
            f"ligand içerikleri farklılaşıyor "
            f"(Referans: `{norm_stats['ligand_summary']}` | Karşılaştırma: `{mut_stats['ligand_summary']}`)"
        )
    elif norm_stats["ligands"] > 0:
        parts.append(f"her ikisinde de aynı ligand grupları (`{norm_stats['ligand_summary']}`) yer alıyor")

    return "📌 **Hızlı Karşılaştırma Özeti:** " + "; ".join(parts) + "."


def show_stats(title, stats):
    st.markdown(f"### {title}")
    meta_lines = [f"**Dosya ve Protein:** {stats['name']}"]
    if stats["bio_class"]:
        meta_lines.append(f"**Biyolojik Görev:** `{stats['bio_class']}`")
    if stats["organism"]:
        meta_lines.append(f"**Organizma:** {stats['organism']}")
    if stats["model_count"] > 1:
        meta_lines.append(f"**NMR Topluluğu:** {stats['model_count']} konformer içeriyor (1. model analiz ediliyor)")
    st.info("  \n".join(meta_lines))

    c1, c2 = st.columns(2)
    with c1:
        st.metric(
            "Aktif Atom Sayısı",
            stats["atoms"],
            help="Su veya ligand temizliği sonrasında analizde kalan toplam atom sayısı.",
        )
        atom_notes = []
        if stats["removed_atoms"] > 0:
            atom_notes.append(f"🧹 {stats['removed_atoms']} filtrelendi")
        if stats["hydrogen_count"] > 0:
            atom_notes.append(f"⚛️ {stats['hydrogen_count']} hidrojen dahil")
        st.caption(" • ".join(atom_notes) if atom_notes else "Filtrelenen atom yok")
    with c2:
        st.metric(
            "Amino Asit Sayısı",
            stats["residues"],
            help="Seçili zincirlerdeki toplam amino asit kalıntısı sayısı.",
        )
        st.caption("Seçili zincirlerin toplamı")

    c3, c4 = st.columns(2)
    with c3:
        st.metric(
            "Seçili Zincir",
            f"{stats['chains']} Adet",
            help="Analize dahil edilen polipeptit zinciri sayısı.",
        )
        st.caption(f"Zincirler: **{stats['chain_ids']}**")
    with c4:
        st.metric(
            "Ligand / Su",
            f"{stats['ligands']} / {stats['water']}",
            help="Proteine bağlı küçük moleküller (heme, iyon, oksijen vb.) ve su molekülleri.",
        )
        if stats["raw_water"] == 0:
            water_status = "Yok"
        elif stats["water_removed"]:
            water_status = f"Temizlendi ({stats['raw_water']})"
        else:
            water_status = f"Görünür ({stats['water']})"
        st.caption(f"Ligand: `{stats['ligand_summary']}` • Su: {water_status}")

    c5, c6 = st.columns(2)
    with c5:
        st.metric(
            "Deneysel Çözünürlük",
            stats["resolution"],
            help="Yapının kaç Angström (Å) netlikte çözüldüğünü gösterir; değer küçüldükçe atomik detay artar.",
        )
        st.caption(stats["resolution_note"])
    with c6:
        st.metric(
            "Ortalama B-Faktör",
            stats["avg_bfactor"],
            help="Atomların termal titreşimini ve yapısal esnekliğini gösterir.",
        )
        st.caption(stats["bfactor_note"])

    st.caption(f"🔬 **Deneysel Yöntem:** `{stats['method']}`")


# =====================================================================
# Çok zincirli çakıştırma yardımcıları
# =====================================================================
def compute_default_chain_pairs(normal_chain_ids, mutant_chain_ids):
    """Önce aynı harfli zincirleri çakışmasız eşleştirir, kalanları boşta kalanlarla sırayla eşler."""
    defaults = {}
    used_mutants = set()

    for n_id in normal_chain_ids:
        if n_id in mutant_chain_ids and n_id not in used_mutants:
            defaults[n_id] = n_id
            used_mutants.add(n_id)

    remaining_mutants = [m for m in mutant_chain_ids if m not in used_mutants]
    rem_iter = iter(remaining_mutants)
    for n_id in normal_chain_ids:
        if n_id not in defaults:
            defaults[n_id] = next(rem_iter, None)

    return defaults


def build_atom_pairs(normal_model, mutant_model, chain_pairs, by_number):
    """Eşleştirilen her zincir çifti için Cα atom çiftlerini üretir."""
    fixed, moving, chain_results = [], [], []
    for n_id, m_id in chain_pairs:
        n_res = [r for r in normal_model[n_id] if is_alignable(r)]
        m_res = [r for r in mutant_model[m_id] if is_alignable(r)]
        if by_number:
            m_lookup = {r.id[1:]: r for r in m_res}
            pairs = [(r, m_lookup[r.id[1:]]) for r in n_res if r.id[1:] in m_lookup]
        else:
            pairs = list(zip(n_res, m_res))
        fixed.extend(a["CA"] for a, _ in pairs)
        moving.extend(b["CA"] for _, b in pairs)
        chain_results.append((n_id, m_id, pairs, len(n_res), len(m_res)))
    return fixed, moving, chain_results


# =====================================================================
# Ana uygulama akışı
# =====================================================================
if normal_file is not None and mutant_file is not None:
    normal_text = normal_file.getvalue().decode("utf-8", errors="ignore")
    mutant_text = mutant_file.getvalue().decode("utf-8", errors="ignore")

    normal_raw = parse_pdb("Normal_Protein", normal_text)
    mutant_raw = parse_pdb("Mutant_Protein", mutant_text)
    if len(normal_raw) == 0 or len(mutant_raw) == 0:
        st.error("Yüklenen dosyalardan en az biri geçerli atom kaydı içermiyor.")
        st.stop()

    normal_inv = get_inventory(normal_raw)
    mutant_inv = get_inventory(mutant_raw)

    # ---------------- Sidebar filtreleri ----------------
    st.sidebar.markdown("---")
    st.sidebar.markdown("### 2️⃣ Yapı Temizleme ve Zincir Seçimi")
    st.sidebar.caption("Analize girecek zincirleri ve su/ligand filtrelerini belirleyin.")

    normal_key = f"normal_{normal_file.name}_{normal_file.size}"
    mutant_key = f"mutant_{mutant_file.name}_{mutant_file.size}"

    normal_filter, norm_water_removed, norm_sel_chains, norm_sel_ligs = filter_controls(
        "🔵 Referans Protein", normal_key, normal_inv
    )
    mutant_filter, mut_water_removed, mut_sel_chains, mut_sel_ligs = filter_controls(
        "🟣 Karşılaştırma Proteini", mutant_key, mutant_inv
    )

    if not normal_filter.chains or not mutant_filter.chains:
        st.warning("Lütfen her iki protein için de sol menüden en az bir zincir seçin.")
        st.stop()

    normal_pdb = to_pdb_string(normal_raw, normal_filter)
    mutant_pdb = to_pdb_string(mutant_raw, mutant_filter)
    normal_structure = parse_pdb("Normal_Filtered", normal_pdb)
    mutant_structure = parse_pdb("Mutant_Filtered", mutant_pdb)
    if len(normal_structure) == 0 or len(mutant_structure) == 0:
        st.error("Filtreleme sonrası yapılardan birinde hiç atom kalmadı. Lütfen sol menüdeki filtreleri kontrol edin.")
        st.stop()

    norm_stats = extract_pdb_stats(normal_raw, normal_inv, normal_structure, normal_file.name, norm_water_removed)
    mut_stats = extract_pdb_stats(mutant_raw, mutant_inv, mutant_structure, mutant_file.name, mut_water_removed)

    # ---------------- Ön inceleme raporu ----------------
    st.markdown("---")
    st.subheader("📊 1. Aşama: Yapısal Ön İnceleme ve Filtre Özeti")
    col1, col2 = st.columns(2)
    with col1:
        show_stats("🔵 Referans (Normal) Protein", norm_stats)
    with col2:
        show_stats("🟣 Karşılaştırma (Mutant) Proteini", mut_stats)

    st.success(build_quick_comparison(norm_stats, mut_stats))

    # ---------------- 3D ön inceleme ----------------
    st.markdown("---")
    st.subheader("🌐 2. Aşama: Filtrelenmiş Proteinlerin 3D Ön İncelemesi")
    st.markdown(
        "**Görsel Anahtar:** 🎗️ **Renkli Şerit:** Protein ana omurgası  |  "
        "🥢 **Top-Çubuk (Ball & Stick):** Bağlı ligand, heme veya tek atomlu iyonlar (ZN, CL vb.)  |  "
        "🔴 **Kırmızı Küre:** Su molekülü (gizlenmediyse)"
    )

    col_3d_1, col_3d_2 = st.columns(2)
    with col_3d_1:
        st.markdown(f"**Referans Protein:** {norm_stats['name']}")
        render_single_structure(normal_pdb)
    with col_3d_2:
        st.markdown(f"**Karşılaştırma Proteini:** {mut_stats['name']}")
        render_single_structure(mutant_pdb)

    # ---------------- Zincir eşleştirme ve çakıştırma ----------------
    st.markdown("---")
    st.subheader("⚙️ 3. Aşama: Çoklu Zincir Eşleştirme ve 3D Çakıştırma")
    st.markdown(
        "İki proteinin 3 boyutlu uzayda üst üste bindirilebilmesi için hangi zincirlerin birbiriyle "
        "kıyaslanacağını belirleyin. Aynı harfli zincirler (`A ↔ A`, `B ↔ B` vb.) çakışma olmayacak şekilde otomatik eşleştirilmiştir."
    )

    # Filtre sonrası gerçekten kalan zincirleri doğrudan filtrelenmiş yapıdan al (KeyError önlenir)
    normal_model = normal_structure.get_list()[0]
    mutant_model = mutant_structure.get_list()[0]
    normal_chain_ids = [c.id for c in normal_model]
    mutant_chain_ids = [c.id for c in mutant_model]

    if not normal_chain_ids or not mutant_chain_ids:
        st.error("Filtreleme sonrası eşleştirilebilecek aktif zincir kalmadı.")
        st.stop()

    pair_options = [None] + mutant_chain_ids
    default_pairs = compute_default_chain_pairs(normal_chain_ids, mutant_chain_ids)

    chain_pairs = []
    pair_cols = st.columns(min(len(normal_chain_ids), 4))
    for i, n_id in enumerate(normal_chain_ids):
        default_m_id = default_pairs.get(n_id)
        default_idx = pair_options.index(default_m_id) if default_m_id in pair_options else 0
        sb_key = f"pair_{normal_key}_{mutant_key}_{n_id}"
        if sb_key in st.session_state and st.session_state[sb_key] not in pair_options:
            st.session_state[sb_key] = default_m_id

        with pair_cols[i % len(pair_cols)]:
            m_id = st.selectbox(
                f"Referans Zincir {chain_label(n_id)} ↔",
                pair_options,
                index=default_idx,
                format_func=lambda c: "— Eşleştirme dışı —" if c is None else f"Karşılaştırma Zincir {chain_label(c)}",
                key=sb_key,
            )
        if m_id is not None:
            chain_pairs.append((n_id, m_id))

    used = [m for _, m in chain_pairs]
    if len(used) != len(set(used)):
        st.warning("⚠️ Aynı karşılaştırma zinciri birden fazla referans zincirle eşleştirildi.")

    with st.expander("🛠️ Gelişmiş Hizalama Ayarları", expanded=False):
        match_mode = st.radio(
            "Amino asit (Cα) eşleştirme yöntemi",
            ["Kalıntı numarasına göre (önerilen)", "Sıraya (indekse) göre"],
            horizontal=True,
            help="Numaraya göre: Aynı PDB kalıntı numarasına sahip amino asitleri eşleştirir; "
                 "arada eksik kalıntı olsa bile kayma yapmaz. Numaralandırmalar tamamen farklıysa sıraya göre seçin.",
        )

    # Dosya, filtre veya zincir seçimi değiştiğinde eski sonucu sıfırlayan imza
    current_signature = (
        normal_key,
        mutant_key,
        norm_sel_chains,
        mut_sel_chains,
        norm_water_removed,
        mut_water_removed,
        norm_sel_ligs,
        mut_sel_ligs,
        tuple(chain_pairs),
        match_mode,
    )

    if st.button("🔄 Yapıları Çakıştır ve Sapmayı Hesapla", type="primary"):
        st.session_state.calc_signature = current_signature

    if st.session_state.get("calc_signature") == current_signature:
        if not chain_pairs:
            st.warning("Çakıştırma başlatmak için en az bir zincir çifti eşleştirin.")
            st.stop()

        with st.spinner("Kabsch algoritması ile 3 boyutlu çakıştırma hesaplanıyor..."):
            by_number = match_mode.startswith("Kalıntı")
            fixed, moving, chain_results = build_atom_pairs(
                normal_model, mutant_model, chain_pairs, by_number=by_number
            )

            if len(fixed) < 3:
                if by_number:
                    st.error(
                        f"Çakıştırma için en az 3 eşleşen amino asit (Cα) gerekli (bulunan: {len(fixed)}). "
                        "İki dosyadaki kalıntı numaralandırması farklı (ör. harf ekli / insertion code veya farklı başlangıç numarası) "
                        "olabilir. Yukarıdaki **🛠️ Gelişmiş Hizalama Ayarları** bölümünden **'Sıraya (indekse) göre'** seçeneğini "
                        "deneyin veya zincir eşleştirmesini kontrol edin."
                    )
                else:
                    st.error(
                        f"Çakıştırma için en az 3 eşleşen amino asit (Cα) gerekli (bulunan: {len(fixed)}). "
                        "Seçili zincirlerin amino asit içerdiğinden emin olun."
                    )
                st.stop()

            super_imposer = Superimposer()
            super_imposer.set_atoms(fixed, moving)
            super_imposer.apply(list(mutant_structure.get_atoms()))  # Seçili ligandlar da birlikte taşınır
            rmsd_value = super_imposer.rms
            aligned_pdb = to_pdb_string(mutant_structure)

            rows = []
            max_chain_info = None
            total_pairs = 0
            identical_pairs = 0

            for n_id, m_id, pairs, n_total, m_total in chain_results:
                total_pairs += len(pairs)
                if pairs:
                    diff = np.array([a["CA"].coord - b["CA"].coord for a, b in pairs])
                    chain_rmsd = float(np.sqrt((diff ** 2).sum(axis=1).mean()))
                    if max_chain_info is None or chain_rmsd > max_chain_info[0]:
                        max_chain_info = (chain_rmsd, f"{chain_label(n_id)} ↔ {chain_label(m_id)}")
                else:
                    chain_rmsd = float("nan")

                mismatches = []
                for a, b in pairs:
                    res_a = a.get_resname().strip()
                    res_b = b.get_resname().strip()
                    if res_a == res_b:
                        identical_pairs += 1
                    else:
                        mismatches.append(f"{res_a}{a.id[1]}{a.id[2].strip()}→{res_b}")

                mismatch_summary = (
                    "Birebir aynı dizi"
                    if not mismatches
                    else f"{len(mismatches)} fark: " + ", ".join(mismatches[:10]) + (" ..." if len(mismatches) > 10 else "")
                )

                rows.append(
                    {
                        "Eşleşen Zincirler": f"Zincir {chain_label(n_id)} ↔ Zincir {chain_label(m_id)}",
                        "Kıyaslanan Kalıntı (Cα)": f"{len(pairs)} (Ref: {n_total} / Karş: {m_total})",
                        "Zincir Sapması — RMSD (Å)": round(chain_rmsd, 3) if not np.isnan(chain_rmsd) else None,
                        "Dizi / Mutasyon Farkları": mismatch_summary,
                    }
                )

            seq_identity = (identical_pairs / total_pairs * 100.0) if total_pairs else 0.0

        # Düşük dizi benzerliği güvenlik uyarısı
        if seq_identity < 25.0:
            st.warning(
                f"⚠️ **Düşük Dizi Özdeşliği Uyarısı (%{seq_identity:.1f}):** Eşleştirilen amino asitlerin büyük çoğunluğu farklı türde. "
                "Birbiriyle alakasız iki protein yüklemiş, yanlış zincirleri eşleştirmiş (ör. A ile B) veya başlangıç kayması "
                "yaşıyor olabilirsiniz; çıkan RMSD değeri biyolojik olarak anlamlı olmayabilir."
            )

        # Otomatik yorum kutusu
        level, msg = interpret_rmsd(rmsd_value)
        getattr(st, level)(f"**Otomatik Yapısal Yorum:** {msg}")

        m1, m2, m3 = st.columns(3)
        m1.metric(
            "🔍 Genel Sapma — Global RMSD (Å)",
            f"{rmsd_value:.3f} Å",
            help="Tüm eşleşen zincirlerin alfa karbon (Cα) atomları arasındaki ortalama uzaysal sapma.",
        )
        m2.metric(
            "🧬 Kıyaslanan Amino Asit (Cα)",
            f"{len(fixed)} kalıntı",
            help="İki protein omurgasında birebir eşleştirilerek hizalamaya katılan amino asit sayısı.",
        )
        m3.metric(
            "🧩 Dizi Özdeşliği",
            f"%{seq_identity:.1f}",
            help="Eşleştirilen pozisyonlarda birebir aynı amino aside sahip kalıntıların oranı.",
        )

        st.markdown("#### 🧩 Zincir Bazlı Sapma ve Dizi Karşılaştırması")
        if max_chain_info is not None:
            st.caption(
                f"📍 **Öne Çıkan Bulgu:** En yüksek yapısal sapma **{max_chain_info[1]}** "
                f"zincir çiftinde (**{max_chain_info[0]:.3f} Å**) gözlemlendi. "
                "*(Not: Zincir sapmaları, tüm proteinin birlikte çakıştırıldığı global konum üzerinden hesaplanır.)*"
            )
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)

        st.subheader("🌐 3D Yapısal Çakıştırma Görünümü")
        st.markdown(
            "* **🔵 Turkuaz (Cyan):** Referans (Normal) Protein  |  "
            "**🟣 Pembe/Mor (Magenta):** Çakıştırılmış Karşılaştırma Proteini"
        )
        render_superimposed_structure(normal_pdb, aligned_pdb)

        st.download_button(
            "💾 Çakıştırılmış Karşılaştırma PDB Dosyasını İndir",
            data=aligned_pdb,
            file_name="mutant_aligned.pdb",
            mime="chemical/x-pdb",
        )
        st.info(
            "💡 İpucu: 3D model üzerinde fareyle sürükleyerek açıyı değiştirebilir, "
            "tekerlek ile yakınlaşıp ligand ve zincir uyumunu inceleyebilirsiniz."
        )

else:
    st.info("👈 Başlamak için sol menüden hem **Referans (Normal)** hem de **Karşılaştırma (Mutant)** PDB dosyalarını yükleyin.")

# Çalıştırmak için terminale: streamlit run app.py