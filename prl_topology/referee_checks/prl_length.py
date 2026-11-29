"""Referee check: PRL length estimate (APS length guide) and abstract character count."""
import re, subprocess, sys
src = open('letter.tex').read()
abstract = re.search(r'\\begin\{abstract\}(.*?)\\end\{abstract\}', src, re.S).group(1).strip()
print('abstract characters (incl. spaces):', len(' '.join(abstract.split())))
body = src.split('\\maketitle', 1)[1].split('\\begin{acknowledgments}')[0]
caps = re.findall(r'\\caption\{(.*?)\}\n\\label', body, re.S)
eqs = re.findall(r'\\begin\{equation\}(.*?)\\end\{equation\}', body, re.S)
text = re.sub(r'\\begin\{figure\*?\}.*?\\end\{figure\*?\}', ' ', body, flags=re.S)
text = re.sub(r'\\begin\{equation\}.*?\\end\{equation\}', ' ', text, flags=re.S)
def words(s):
    s = re.sub(r'\\cite\{[^}]*\}|\\label\{[^}]*\}|\\eqref\{[^}]*\}|\\ref\{[^}]*\}', ' X ', s)
    s = re.sub(r'\$[^$]*\$', ' X ', s)
    s = re.sub(r'\\[a-zA-Z]+\*?', ' ', s)
    s = re.sub(r'[{}~\[\]]', ' ', s)
    return len([w for w in s.split() if re.search(r'\w', w)])
wt, wc = words(text), sum(words(c) for c in caps)
weq = 16*len(eqs)          # one-line single-column displayed equations
# figure equivalents from the PDF figure aspect ratios (width/height)
def aspect(p):
    out = subprocess.run(['pdfinfo', p], capture_output=True, text=True).stdout
    w, h = map(float, re.search(r'Page size:\s*([\d.]+) x ([\d.]+)', out).groups())
    return w/h
a1, a2, a3 = (aspect(f'fig/fig{i}') for i in ['1_concept.pdf', '2_genus.pdf', '3_matter.pdf'])
wf = (300/a1 + 40) + (150/a2 + 20) + (150/a3 + 20)
print(f'text {wt}, captions {wc}, equations {weq}, figures {wf:.0f} (aspects {a1:.2f},{a2:.2f},{a3:.2f})')
print('total estimate:', round(wt + wc + weq + wf), 'vs PRL limit 3750')
