# ProteinIQ 🧬
### AI-Powered Protein Structure → Function Predictor

[![Python](https://img.shields.io/badge/Python-3.12-blue?logo=python)](https://python.org)
[![Flask](https://img.shields.io/badge/Flask-3.0-green?logo=flask)](https://flask.palletsprojects.com)
[![License](https://img.shields.io/badge/License-MIT-yellow)](LICENSE)
[![Status](https://img.shields.io/badge/Status-Active-success)]()

A professional bioinformatics web application that takes a protein sequence (FASTA or PDB) and predicts its biological function, active sites, ligand interactions, motifs, and physicochemical properties — all in one click.

---

## 🖥️ Demo Screenshot

> Upload a FASTA sequence → Get instant predictions

---

## ✨ Features

| Feature | Description |
|---|---|
| 🔬 **Function Prediction** | Classifies protein into 10 family types with confidence scores |
| ⚗️ **Physicochemical Properties** | MW, pI, GRAVY, instability index, aliphatic index, net charge |
| 🧱 **Secondary Structure** | α-Helix, β-Sheet, Random Coil % prediction |
| 🔍 **Motif Detection** | 8+ patterns — glycosylation, phosphorylation, signal peptides |
| 🎯 **Active Site Prediction** | Catalytic triads, metal binding, P-loops, disulfide bonds |
| 💊 **Ligand Interactions** | Predicts ATP, metal ions, heme, lipid binding with affinity |
| 📊 **Hydrophobicity Profile** | Kyte-Doolittle plot with TM helix detection |
| 🔎 **BLAST Search** | Search against UniProtKB/Swiss-Prot database |
| 📄 **PDF Report** | Downloadable professional analysis report |
| 🗄️ **History** | SQLite-backed analysis history |

---

## 🛠️ Tech Stack

- **Backend** — Python 3.12, Flask, Biopython, Scikit-learn, NumPy
- **Frontend** — HTML5, CSS3, Vanilla JavaScript, Chart.js
- **Database** — SQLite
- **Reports** — ReportLab
- **Algorithms** — Kyte-Doolittle, Chou-Fasman, Henderson-Hasselbalch, Walker A/B motifs

---

## 📁 Project Structure