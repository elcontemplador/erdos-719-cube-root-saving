"""Write the manuscript in LaTeX from this directory. Python 3.10+."""
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
HEADER = r"""\documentclass[a4paper,11pt]{article}
\usepackage[top=23mm,bottom=22mm,left=21.5mm,right=21.5mm,headheight=16pt,headsep=9mm,footskip=12mm]{geometry}
\usepackage[cmex10]{amsmath}
\usepackage{amssymb,booktabs,xcolor,graphicx,fancyhdr,hyperref}
\definecolor{ink}{HTML}{152E47}
\definecolor{slate}{HTML}{445A70}
\definecolor{forest}{HTML}{006851}
\definecolor{rulegray}{HTML}{BDCDCF}
\hypersetup{colorlinks=true,urlcolor=forest,linkcolor=forest,citecolor=forest,
 pdfauthor={elcontemplador},pdftitle={A cube-root saving for integral face covers in Erdos problem 719},
 pdfsubject={Research draft on Erdos problem 719},
 pdfdisplaydoctitle=true,bookmarksopen=true}
\urlstyle{same}
\raggedbottom
\setlength{\parskip}{3.3pt plus 1pt minus 1pt}
\linespread{0.965}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{2.3em}
\clubpenalty=10000 \widowpenalty=10000 \displaywidowpenalty=10000
\setlength{\topsep}{3pt}
\setlength{\itemsep}{1pt}
\setlength{\abovedisplayskip}{6pt plus 1pt minus 2pt}
\setlength{\belowdisplayskip}{6pt plus 1pt minus 2pt}
\setlength{\textfloatsep}{12pt}
\setlength{\intextsep}{10pt}
\renewcommand{\labelitemi}{\textcolor{forest}{\raisebox{.18ex}{\scriptsize$\bullet$}}}
\pagestyle{fancy}\fancyhf{}
\lhead{\sffamily\small\color{ink}\bfseries Extremal combinatorics \space / \space Erd\H os 719}
\rhead{\sffamily\small\color{slate}Integral face covers}
\renewcommand{\headrulewidth}{0.35pt}
\lfoot{\small\sffamily\color{slate}elcontemplador\qquad 31 December 2026}
\rfoot{\sffamily\large\bfseries\color{ink}\thepage}
\makeatletter
\renewcommand{\section}{\@startsection{section}{1}{0pt}{-2.0ex plus -.4ex minus -.2ex}{.55ex plus .1ex}{\color{ink}\sffamily\bfseries\large}}
\renewcommand{\subsection}{\@startsection{subsection}{2}{0pt}{-1.6ex plus -.4ex minus -.2ex}{.38ex plus .1ex}{\color{forest}\sffamily\bfseries\normalsize}}
\makeatother
\begin{document}
\color{ink}
\thispagestyle{empty}
\pdfbookmark[0]{A cube-root saving}{top}
{\small\bfseries\sffamily\color{forest} EXTREMAL COMBINATORICS \quad / \quad ERD\H OS 719 \hfill 31 DECEMBER 2026}\par\vspace{8pt}
{\LARGE\bfseries A cube-root saving for integral face covers\par}\vspace{6pt}
{\large\bfseries elcontemplador} \quad {\sffamily\color{slate} with OpenAI Codex (GPT-6)}\par\vspace{6pt}
{\color{rulegray}\hrule height .7pt}\vspace{5pt}"""



REVIEW = r"""
\vspace{7pt}
\textcolor{forest}{\bfseries\sffamily PARTIAL RESULT}\qquad
\href{https://erdosproblemaday.com/problem/719}{Erd\H os problem 719}\par
For a family of distinct $k$-element sets, how many of their $(k-1)$-element faces suffice to cover them all? Write $\tau$ for that minimum and $\nu$ for the largest number of sets one can take without repeating a face. We prove that for some absolute $c>0$ and all sufficiently large $k$,
\[
 \boxed{\displaystyle \tau\le (k-c k^{1/3})\,\nu.}
\]
There is no bound on the number of points, the number of sets or the number of sets through any face. The estimate improves the logarithmic saving in the unrestricted large-rank result of Javi Lopez. It does not lower his explicit rank threshold. The Erd\H os--Sauer problem for all ranks remains open.\par
\subsection*{Two orders for the same list}
Start with the $k\nu$ faces of a maximum packing. After marking some for deletion, the cost of protecting the rest of the family must be subtracted from the expected savings. A second random experiment bounds that cost.\par
\vskip6pt
\begin{center}
\setlength{\tabcolsep}{6pt}\renewcommand{\arraystretch}{1.18}
\begin{tabular}{@{}lccc@{}}
 \toprule
 \textsf{Price of a batch} & $D_3$ (high) & $D_2$ & $D_1$ (low)\\
 \midrule
 \textcolor{forest}{\textsf{Buy covering faces}} & first & $\longrightarrow$ & last\\
 \textcolor{forest}{\textsf{Select a packing}} & last & $\longleftarrow$ & first\\
 \bottomrule
\end{tabular}\end{center}
After the clipping step in Part V, we sort by the adjusted prices. At price $D$, the target probability contains a factor $1/D$. The total target at earlier neighbours is at most about $\log D$. We increase the conditional probability of a surviving set to compensate for the choices that might already have excluded it. The geometry of common neighbours bounds the resulting correlations.\par
\subsection*{Where to check the proof}
\textbf{I.} Parameters and reduction to two inequalities. \textbf{II.} A conditional budget in each direction of a finite projective plane gives the joint probability bound (4).
\textbf{III.} Equations (6)--(9) control selection by a change of probability law.
\textbf{IV.} A preliminary truncation removes any dependence on the ground-set size.
\textbf{V.} Prices and conditional loads link the two orders.
\textbf{VI.} The packing comparison proves the cost estimate.\par
\vfill
{\small\color{slate}The proof uses no computational input. Three optional programs test finite instances and changes to individual rules. Sources and credit appear on the last page.}\par
"""

def inline(line):
    def link(m):
        label, target = m.groups()
        if target.endswith(".md") and not target.startswith("https://"):
            return label
        target = target.replace("%", r"\%").replace("~",r"\string~").replace("#",r"\#")
        return r'\href{' + target + '}{' + label + '}'
    line = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', link, line)
    line = re.sub(r'\*\*(.+?)\*\*', r'\\textbf{\1}', line)
    line = line.replace("Hölder",r'H\"older')
    line = line.replace("Fejér",r"Fej\'er")
    line = line.replace("Erdős", r"Erd\H{o}s").replace("§3", "Section 3")
    line = re.sub(r'`([^`]+)`', r'\\textsf{\1}', line)
    return line




def paper(file, part):
    rows = (ROOT/file).read_text(encoding="utf-8").splitlines()
    result = []
    mode = ""
    if part:
        result.append(r"\par\bigskip" if part=="III" else r"\clearpage")
        result.append(r"\phantomsection\pdfbookmark[0]{"+inline(rows[0][2:])+"}{p"+part+r"}\section*{Part "+inline(rows[0][2:])+"}")
    current = []
    def flush():
        if current:
            result.append(inline(" ".join(current))+r"\par")
            current.clear()
    lines = iter(rows[1:])
    for row in lines:
        newpages = {
            "I": ("Parts III",), "II": ("## 3. The budget", "## 5. Joint"), "III": ("## 2. Suppressing", "## 4. A rounding"),
            "IV": ("## 3. Truncation",), "V": ("* For a common external face and exactly",), "VI": ()
        }
        if row.startswith(newpages[part]):
            flush()
            result.append(r"\clearpage")
        if row == "~~~sh":
            flush()
            result.append(r"\begin{quote}\sffamily\small")
            for command in lines:
                if command == "~~~":
                    break
                result.append(command+r"\par")
            result.append(r"\end{quote}")
            continue
        if row == "$$":
            if current:
                result.append(inline(" ".join(current)))
                current.clear()
            eqn = []
            for item in lines:
                if item == "$$":
                    break
                eqn.append(item)
            else:
                raise ValueError("unclosed formula")
            result.append(r"\["+" ".join(eqn)+r"\]")
            continue
        if row.startswith("### "):
            flush()
            result.append(r"\subsection*{"+inline(row[4:])+"}")
            continue
        if row.startswith("## "):
            flush()
            title = inline(row[3:])
            result.append((r"\subsection*{" if part else r"\section*{")+title+"}")
            continue
        kind = ("itemize" if row.startswith("* ") else
                "enumerate" if re.match(r"\d+\. ", row) else "")
        if kind != mode:
            flush()
            if mode:
                result.append(r"\end{"+mode+"}")
            if kind:
                result.append(r"\begin{"+kind+"}")
            mode = kind
        if kind:
            result.append(r"\item "+inline(row.split(" ", 1)[1]))
        elif row:
            current.append(row)
        else:
            flush()
    flush()
    if mode:
        result.append(r"\end{"+mode+"}")
    return "\n".join(result)




def references():
    lines = (ROOT/"README.md").read_text(encoding="utf-8")
    records = lines.split("## Relation to previous work")[1].split("## Reproduce")[0]
    out = [r"\clearpage\phantomsection\pdfbookmark[0]{Sources and checks}{sources}\section*{Related work and sources}"]
    for entry in records.splitlines():
        if entry.startswith("* "):
            out.append(inline(entry[2:])+r"\par")
    out += [r"\subsection*{Reproducible checks}",
            r"Optional Python 3.10+ commands, run in the repository with the standard library only.\par",
            r"{\sffamily\small python3 -I -B marking.py\quad python3 -I -B rounding.py\quad python3 -I -B prices.py\par}",
            r"These programs check finite planes, restricted choices of marks, exact probabilities of stopped selection processes and the pricing argument on small families. They include tests of altered rules and do not establish the theorem.\par",
            r"\subsection*{Provenance}",
            inline(lines.split("## Provenance")[1].strip())+r"\par",
            r"\vspace{5pt}\textcolor{forest}{\url{https://github.com/elcontemplador/erdos-719-cube-root-saving}}"]
    return "\n".join(out)


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv)>1 else Path("covers.tex")
    content = [HEADER, REVIEW, paper("RESULT.md", "I"), paper("MARKING.md", "II"),
               paper("ROUNDING.md", "III"), paper("TRIM.md","IV"),
               paper("PRICES.md","V"), paper("CLOSURE.md","VI"), references(), r"\end{document}"]
    target.write_text("\n".join(content)+"\n", encoding="utf-8")
