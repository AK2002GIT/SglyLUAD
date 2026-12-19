# Input files

All inputs are public. Put them at the paths below (relative to the main folder). The md5 values are the ones the scripts check; a different file makes the check print a difference or stop the run. Exact sources, releases and download dates are in Table SM1 of the Supplementary Methods of the article.

No input file is included in this archive: they are large, or third-party files that must be downloaded from their providers.

## CPTAC lung adenocarcinoma (Glycoprotein-Notebook, Zenodo record 14019975, version 1, CC BY 4.0)

Zhang et al. (2025) processed the CPTAC LUAD data (Proteomic Data Commons study PDC000149) into the files below. Keep the two zip files and unpack them in `data/raw/`.

| Path | Content | md5 |
|---|---|---|
| `data/raw/LUAD_P_PDC000149.zip` | data files of the cohort | 8d29ffce58d8dacd8307df31c931b61c |
| `data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv` | intact glycopeptide (glycoform) log2 ratios, cleaned | 8387762b4cc1f450d870f381523f3afb |
| `data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/nglycoform-glycosite_matrix-log2_ratios-MD_norm.tsv` | the same before cleaning (data check 1) | 450fbb651271c91ccf1b76297d9df4fa |
| `data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_proteomics_gene_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv` | protein abundance | 0c9f189b054b31347ebf34c447c1a9c7 |
| `data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_RNAseq_gene_RSEM_coding_UQ_1500_log2_GPNB_cleaned.tsv` | RNA | a7ed7c4a41de979ac43e5d56cb7e82a7 |
| `data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_phospho_site_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv` | phosphosites | 37f8b9a337c246c86f932250e91f0bc8 |
| `data/raw/pre-computed.zip` | the authors' pre-computed results | cb3e599751b267cd4394e85f50e0d692 |
| `data/raw/pre-computed/pre-computed/LUAD_P_PDC000149/diff/` | the authors' tumour vs normal tables (`glyco_diff_tumor_nat.tsv`, `protein_diff_tumor_nat.tsv`), read by script 09 | |
| `data/raw/Gillette2020_TableS1.xlsx` | Table S1 of Gillette et al. (2020), clinical and molecular annotation of the cohort | 1f09ac22b21744499749c768cc5f24e7 |

## TCGA lung adenocarcinoma (UCSC Xena, https://xenabrowser.net)

| Path | Content | md5 |
|---|---|---|
| `data/raw/TCGA.LUAD.sampleMap_HiSeqV2.gz` | IlluminaHiSeq RNA, RSEM log2(x+1) | bcff7dfabf3da82ce215bd2649c4dd4a |
| `data/raw/TCGA.LUAD.sampleMap_LUAD_clinicalMatrix` | phenotype table | 78fa8a7c22a70f6d404f3d6ac6513a4a |
| `data/raw/TCGA_LUAD_survival.tsv` | curated survival (TCGA-CDR, Liu et al. 2018) | fbcc4466d5284f9ebae0f3960d00b551 |

## Annotation

| Path | Content | md5 |
|---|---|---|
| `data/raw/gencode.v42.pc_translations.fa.gz` | GENCODE v42 protein-coding translations (the reference of the Glycoprotein-Notebook files) | 2b83b9c1751f60a7cc3ad499973a80af |
| `data/raw/table_S3_surfaceome.xlsx` | SURFY in silico human surfaceome, Table S3 (Bausch-Fluck et al., 2018) | bf95ed25ffc933fbe0c0383ab19b8652 |
| `data/raw/surfaceome_ids.txt` | UniProt names of the SURFY "surface" proteins (2,886), one per line; script 19 checks that this list equals the surface rows of Table S3 | 0203354b0a923fcb4158580c09e8598b |
| `data/raw/goa_human.gaf.gz` | Gene Ontology annotation, human | 3d16e91814f541afc3cdb03153ae0f55 |
| `data/raw/go-basic.obo` | Gene Ontology | 26de643e50af9a1588f9a31062348cc4 |
| `data/raw/UniProt2Reactome_All_Levels.txt` | Reactome, UniProt to pathway, all levels | 02474d270915a4710a1086b4159988fe |

## Human Lung Cell Atlas (CELLxGENE)

| Path | Content | md5 |
|---|---|---|
| `data/raw/CELLxGENE_HLCA_full.h5ad` | integrated Human Lung Cell Atlas, full (Sikkema et al., 2023); 21,860,171,922 bytes (script 21 checks the size) | af92edde70af8e18a4cd42649389946c |

## From the SqnPAN folder (companion code, https://doi.org/10.5281/zenodo.24184204)

Scripts 06, 19 and 27 read these files from the SqnPAN folder (next to this folder, or at `SQNPAN_ROOT`). The first four are downloads described in the SqnPAN `data/README_data.md`; the last five are written by the SqnPAN scripts (AlphaFold archive check and per-residue structure features; see the SqnPAN `README.md` for the run order).

| Path inside the SqnPAN folder | Content | md5 |
|---|---|---|
| `data/raw/Uniprot/stream.gz` | UniProtKB/Swiss-Prot human reviewed, release 2026_03 | af9af22f1e6eea80e96751c93c9da2b3 |
| `data/raw/Uniprot/uniprot_2026_03_features_stream.gz` | same entries, feature columns (topology, signal peptide, subcellular location, domains, sites) | bf26668a884779609e7c1fe46bb6aec4 |
| `data/raw/nglycositeatlas/HumanAll.xlsx` | N-GlycositeAtlas, human table | 23d97d828400e59f1ca0837b5d59cf8a |
| `data/raw/alphafold/UP000005640_9606_HUMAN_v6.tar` | AlphaFold Protein Structure Database, human proteome v6 (never unpacked) | 5bc6bf3812832ceb6fe8f7c9d64fd6be |
| `data/processed/P2_04_alphafold_use.tsv` | AlphaFold model use table | bc009789438ac60310524d4ef3e6f901 |
| `data/processed/P2_04_alphafold_index.tsv` | index of the AlphaFold archive | b674fa1d5c67da8bbfa5145f30ebadf1 |
| `data/processed/P2_04_alphafold_models.tsv`, `P2_04_alphafold_sequences.tsv` | model and sequence tables of the archive | |
| `data/processed/P2_07_residues.tsv.gz` | per-residue pLDDT and relative solvent exposure | 9681c55c6f177dd128ad9ab64fec12fd |

## Included in this archive

| Path | Content |
|---|---|
| `results/reglyco/<gene>/` | Re-Glyco outputs for the nine proteins of the cell-surface atlas (input model, glycosylated model, report, torsions, validation, GlycoShape attribution) |
| `results/tables/19b_reglyco_filled_run1.tsv` | the Re-Glyco input sheet of script 19 with the glycan choices and clash results filled in by hand |
| `supplementary/SglyLUAD_SupplementaryTables_S01_S02.xlsx` to `_S06_S28.xlsx` | Supplementary Tables S1 to S28 of the article (S1 and S2 as revised by script 27) |
| `supplementary/first_submission/SglyLUAD_SupplementaryTables_S01_S02.xlsx` | Tables S1 and S2 of the first submission, the input of script 27 |
