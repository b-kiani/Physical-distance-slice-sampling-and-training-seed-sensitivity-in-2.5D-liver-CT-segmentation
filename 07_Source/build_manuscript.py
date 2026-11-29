"""Build the Scientific Reports manuscript (.docx) from manuscript_src.tex.
Resolves citations (numbered by first appearance, Nature style), supplementary cross-references,
author-action markers and numbered equations, then converts with pandoc and post-processes the Word file."""
import re, subprocess, sys, json
from pathlib import Path
from PIL import Image

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "build"; OUT.mkdir(exist_ok=True)
FIGS = Path("/home/claude/stage2/figs_v3")
import tables as TB

REFS = {
"wardhana2021": r"Wardhana, G., Naghibi, H., Sirmacek, B. \& Abayazid, M. Toward reliable automatic liver and tumor segmentation using convolutional neural network based on 2.5D models. \emph{Int. J. Comput. Assist. Radiol. Surg.} \textbf{16}, 41--51 (2021).",
"zhao2021": r"Zhao, Z., Ma, Z., Liu, Y., Zeng, Z. \& Chow, P. K. H. Multi-slice dense-sparse learning for efficient liver and tumor segmentation. In \emph{Proc. 43rd Annu. Int. Conf. IEEE Eng. Med. Biol. Soc. (EMBC)} 3582--3585 (2021).",
"wang2020": r"Wang, S. et al. Conquering data variations in resolution: a slice-aware multi-branch decoder network. \emph{IEEE Trans. Med. Imaging} \textbf{39}, 4174--4185 (2020).",
"li2018": r"Li, X. et al. H-DenseUNet: hybrid densely connected UNet for liver and tumor segmentation from CT volumes. \emph{IEEE Trans. Med. Imaging} \textbf{37}, 2663--2674 (2018).",
"pourtaherian2018": r"Pourtaherian, A. et al. Robust and semantic needle detection in 3D ultrasound using orthogonal-plane convolutional neural networks. \emph{Int. J. Comput. Assist. Radiol. Surg.} \textbf{13}, 1321--1333 (2018).",
"tian2021": r"Tian, Y. et al. Fully-automated functional region annotation of liver via a 2.5D class-aware deep neural network with spatial adaptation. \emph{Comput. Methods Programs Biomed.} \textbf{200}, 105818 (2021).",
"kumar2024": r"Kumar, A. et al. A flexible 2.5D medical image segmentation approach with in-slice and cross-slice attention. \emph{Comput. Biol. Med.} \textbf{182}, 109173 (2024).",
"hung2024": r"Hung, A. L. Y. et al. CSAM: a 2.5D cross-slice attention module for anisotropic volumetric medical image segmentation. In \emph{Proc. IEEE/CVF Winter Conf. Appl. Comput. Vis. (WACV)} 5923--5932 (2024).",
"huang2026": r"Huang, D. et al. MOSformer: momentum encoder-based inter-slice fusion transformer for medical image segmentation. \emph{Biomim. Intell. Robot.} \textbf{6}, 100298 (2026).",
"wu2022": r"Wu, Z., Wei, J., Wang, J. \& Li, R. Slice imputation: multiple intermediate slices interpolation for anisotropic 3D medical image segmentation. \emph{Comput. Biol. Med.} \textbf{147}, 105667 (2022).",
"bouthillier2021": r"Bouthillier, X. et al. Accounting for variance in machine learning benchmarks. In \emph{Proc. Mach. Learn. Syst. (MLSys)} \textbf{3} (2021).",
"christodoulou2024": r"Christodoulou, E. et al. Confidence intervals uncovered: are we ready for real-world medical imaging AI? In \emph{Medical Image Computing and Computer Assisted Intervention -- MICCAI 2024}, Lecture Notes in Computer Science \textbf{15010}, 124--133 (Springer, 2024).",
"isensee2024": r"Isensee, F. et al. nnU-Net revisited: a call for rigorous validation in 3D medical image segmentation. In \emph{Medical Image Computing and Computer Assisted Intervention -- MICCAI 2024}, Lecture Notes in Computer Science \textbf{15009}, 488--498 (Springer, 2024).",
"varoquaux2022": r"Varoquaux, G. \& Cheplygina, V. Machine learning for medical imaging: methodological failures and recommendations for the future. \emph{NPJ Digit. Med.} \textbf{5}, 48 (2022).",
"reinke2024": r"Reinke, A. et al. Understanding metric-related pitfalls in image analysis validation. \emph{Nat. Methods} \textbf{21}, 182--194 (2024).",
"maierhein2024": r"Maier-Hein, L. et al. Metrics reloaded: recommendations for image analysis validation. \emph{Nat. Methods} \textbf{21}, 195--212 (2024).",
"podobnik2024": r"Podobnik, G. \& Vrtovec, T. Understanding implementation pitfalls of distance-based metrics for image segmentation. Preprint at https://arxiv.org/abs/2410.02630 (2024).",
"podobnik2025": r"Podobnik, G. \& Vrtovec, T. MeshMetrics: a precise implementation of distance-based image segmentation metrics. Preprint at https://arxiv.org/abs/2509.05670 (2025).",
"wasserthal2023": r"Wasserthal, J. et al. TotalSegmentator: robust segmentation of 104 anatomic structures in CT images. \emph{Radiol. Artif. Intell.} \textbf{5}, e230024 (2023).",
"tejani2024": r"Tejani, A. S. et al. Checklist for Artificial Intelligence in Medical Imaging (CLAIM): 2024 update. \emph{Radiol. Artif. Intell.} \textbf{6}, e240300 (2024).",
"bilic2023": r"Bilic, P. et al. The Liver Tumor Segmentation Benchmark (LiTS). \emph{Med. Image Anal.} \textbf{84}, 102680 (2023).",
"wasserthal2023ds": r"Wasserthal, J. Dataset with segmentations of 117 important anatomical structures in 1228 CT images (v2.0.1). \emph{Zenodo} https://doi.org/10.5281/zenodo.10047292 (2023).",
"ji2022": r"Ji, Y. et al. AMOS: a large-scale abdominal multi-organ benchmark for versatile medical image segmentation. In \emph{Adv. Neural Inf. Process. Syst. (Datasets and Benchmarks Track)} \textbf{35}, 36722--36732 (2022).",
"kavur2021": r"Kavur, A. E. et al. CHAOS Challenge -- combined (CT-MR) healthy abdominal organ segmentation. \emph{Med. Image Anal.} \textbf{69}, 101950 (2021).",
"kiani2026": r"Kiani Kalejahi, B., Khan, S. \& Rajabi, M. J. GDNet: a robust 2.5D multimodal MRI brain tumor segmentation framework with EMA stabilization and tumor-aware sampling. \emph{J. Imaging} \textbf{12}, 288 (2026).",
"isensee2021": r"Isensee, F., Jaeger, P. F., Kohl, S. A. A., Petersen, J. \& Maier-Hein, K. H. nnU-Net: a self-configuring method for deep learning-based biomedical image segmentation. \emph{Nat. Methods} \textbf{18}, 203--211 (2021).",
"tang2022": r"Tang, Y. et al. Self-supervised pre-training of Swin transformers for 3D medical image analysis. In \emph{Proc. IEEE/CVF Conf. Comput. Vis. Pattern Recognit. (CVPR)} 20698--20708 (2022).",
"nikolov2021": r"Nikolov, S. et al. Clinically applicable segmentation of head and neck anatomy for radiotherapy: deep learning algorithm development and validation study. \emph{J. Med. Internet Res.} \textbf{23}, e26151 (2021).",
"owen2007": r"Owen, A. B. The pigeonhole bootstrap. \emph{Ann. Appl. Stat.} \textbf{1}, 386--411 (2007).",
"satterthwaite1946": r"Satterthwaite, F. E. An approximate distribution of estimates of variance components. \emph{Biometrics Bull.} \textbf{2}, 110--114 (1946).",
"li2024": r"Li, W. et al. AbdomenAtlas: a large-scale, detailed-annotated, \& multi-center dataset for efficient transfer learning and open algorithmic benchmarking. \emph{Med. Image Anal.} \textbf{97}, 103285 (2024).",
"he2025": r"He, Y. et al. VISTA3D: a unified segmentation foundation model for 3D medical imaging. In \emph{Proc. IEEE/CVF Conf. Comput. Vis. Pattern Recognit. (CVPR)} 20863--20873 (2025).",
"luo2022": r"Luo, X. et al. WORD: a large scale dataset, benchmark and clinical applicable study for abdominal organ segmentation from CT image. \emph{Med. Image Anal.} \textbf{82}, 102642 (2022).",
"monai2022": r"Cardoso, M. J. et al. MONAI: an open-source framework for deep learning in healthcare. Preprint at https://arxiv.org/abs/2211.02701 (2022).",
"schuirmann1987": r"Schuirmann, D. J. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. \emph{J. Pharmacokinet. Biopharm.} \textbf{15}, 657--680 (1987).",
"bassi2024": r"Bassi, P. R. A. S. et al. Touchstone benchmark: are we on the right way for evaluating AI algorithms for medical segmentation? In \emph{Adv. Neural Inf. Process. Syst. (Datasets and Benchmarks Track)} \textbf{37}, 15184--15201 (2024).",
}

SUPP_TABLES = ["prior", "cohort", "s1est", "s1var", "cov", "fact", "strata", "lcc1", "lost", "budget", "absfull", "var2", "ctrl", "cohorts", "review", "sub", "checks", "metric", "prov"]
SUPP_FIGS = ["reviewfig", "trace"]

TITLE = "Physical-distance slice sampling and training-seed sensitivity in 2.5D liver CT segmentation"
TITLEPAGE = r"""\title{%s}
\maketitle

Behnam Kiani Kalejahi\textsuperscript{1,2,*} and Mohammad Javad Rajabi\textsuperscript{2}

\textsuperscript{1}Department of Computer Science, School of Engineering, Central Asian University, Tashkent, Uzbekistan

\textsuperscript{2}Faculty of Data Science and Information Technology, INTI International University, Putra Nilai, Malaysia

\textsuperscript{*}Corresponding author: Behnam Kiani Kalejahi (b.kiani@centralasian.uz; ORCID 0000-0002-7118-0382)

M. J. Rajabi: \AA{institutional e-mail; ORCID}
""" % TITLE

def tables_block():
    t1 = TB.table1(); t2 = TB.table2()
    return ("\\section*{Tables}\n\\begin{table}\n\\caption{Table 1. Absolute performance on the Basel release (common grid).}\n" + t1 + "\n\\end{table}\n\n"
            "Dice in \\%, distances in mm. Columns 2--7 refer to the 70 reference-positive CTs and columns 8--9 to the 19 reference-negative CTs; local models contribute one prediction per scan and seed. "
            "Stage 1 models were trained for 1,920 updates and Stage 2 models for 7,680; controls use the first six prespecified seeds. LCC, largest connected component. Volume error is the median absolute volume error in \\% of reference volume over all positive predictions. "
            "Pretrained rows are from the Stage 1 archive. \\textsuperscript{b}Finite evaluations only (68/70).\n\n"
            "\\begin{table}\n\\caption{Table 2. Linear ±3-mm minus adjacent sampling on Basel: Stage 1 and the Stage 2 confirmatory analysis.}\n" + t2 + "\n\\end{table}\n\n"
            "Intervals are 95\\% unless stated. \\textsuperscript{a}Prespecified interval in both stages. Scan-only intervals hold the trained models fixed. Stage 2 HD95 panel excludes s0907, s0951 and s1428, which had empty predictions at one or more seeds. "
            "Equivalence: two one-sided tests at 5\\% using 90\\% crossed bootstrap intervals and study-defined working margins without clinical endorsement. df, degrees of freedom; pp, percentage points; NSD, normalised surface Dice.\n")


FIGFILES = ["Fig1_flowchart.png", "Fig2_operator_architecture.png", "Fig3_forest.png", "Fig4_mechanism.png",
            "Fig5_seeds.png", "Fig6_components.png"]


def figures_block():
    out = ["\\section*{Figures}"]
    for i, f in enumerate(FIGFILES, 1):
        im = Image.open(FIGS / f).convert("RGB")
        w = 1650
        if im.width > w:
            im = im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
        p = OUT / f"embed_fig{i}.jpg"
        im.save(p, quality=86, optimize=True)
        out.append("\\textbf{Figure %d}\n\n\\includegraphics[width=6.3in]{%s}\n" % (i, p))
    return "\n".join(out)


def cite_ranges(nums):
    nums = sorted(set(nums)); parts = []; i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        parts.append(str(nums[i]) if j == i else (f"{nums[i]},{nums[j]}" if j == i + 1 else f"{nums[i]}--{nums[j]}"))
        i = j + 1
    return "[" + ",".join(parts) + "]"


def main():
    s = (HERE / "manuscript_src.tex").read_text()
    order = []
    for m in re.finditer(r"\\cite\{([^}]*)\}", s):
        for k in m.group(1).split(","):
            k = k.strip()
            if k not in order:
                order.append(k)
    missing = [k for k in order if k not in REFS]; unused = [k for k in REFS if k not in order]
    assert not missing, missing
    num = {k: i + 1 for i, k in enumerate(order)}
    s = re.sub(r"\s*\\cite\{([^}]*)\}", lambda m: " " + cite_ranges([num[k.strip()] for k in m.group(1).split(",")]), s)
    s = re.sub(r"\\ST\{(\w+)\}", lambda m: "Supplementary Table S%d" % (SUPP_TABLES.index(m.group(1)) + 1), s)
    s = re.sub(r"\\SF\{(\w+)\}", lambda m: "Supplementary Fig. S%d" % (SUPP_FIGS.index(m.group(1)) + 1), s)
    s = s.replace("\\TITLEPAGE", TITLEPAGE)
    s = re.sub(r"\\KEYWORDS\{([^}]*)\}", r"\\textbf{Keywords:} \1", s)
    s = re.sub(r"\\EQ\{(\d+)\}\{(.*?)\}\n", lambda m: "\n\nEQNMARK $%s$ EQNNUM(%s)\n\n" % (m.group(2), m.group(1)), s, flags=re.S)
    refs = "\\section*{References}\n\\begin{enumerate}\n" + "\n".join("\\item " + REFS[k] for k in order) + "\n\\end{enumerate}\n"
    s = s.replace("\\REFERENCES", refs).replace("\\TABLES", tables_block()).replace("\\FIGURES", figures_block())
    s = re.sub(r"\\AA\{(.*?)\}(?=[\s.]|$)", lambda m: "[AUTHOR TO COMPLETE: %s]" % m.group(1), s, flags=re.S)
    assert "\\AA{" not in s
    (OUT / "manuscript_resolved.tex").write_text(s)
    json.dump(dict(order=order, unused=unused), open(OUT / "citation_order.json", "w"), indent=1)
    print("references cited:", len(order), "unused:", unused)


if __name__ == "__main__":
    main()
