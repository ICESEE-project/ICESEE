"""Render the handbook as one navigable manual with Pandoc and LuaLaTeX."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlsplit, quote

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BOOK = ROOT / 'docs/handbook'
SITE = 'https://github.com/ICESEE-project/ICESEE/blob/continuation/letkf-r3/'
CHAPTERS = [
    'README', 'student-tutorial', 'sample-runs', 'deployment', 'configuration',
    'parallelization-modes', 'numerics', 'observation-coverage', 'inversion-and-inference',
    'coupling-icepack', 'pine-island-forecasts', 'coupling-issm', 'operations',
    'production-readiness', 'architecture', 'application-onboarding', 'model-integration',
    'current-developments', 'testing-and-contributing', 'literature',
]


def pandoc(source, fmt, target):
    return subprocess.run(['pandoc', '-f', fmt, '-t', target, '--wrap=none',
                           '--syntax-highlighting=none'], input=source,
                          capture_output=True, check=True, text=True).stdout


def contents(node):
    if isinstance(node, dict):
        yield node
        yield from contents(node.get('c'))
    elif isinstance(node, list):
        for entry in node:
            yield from contents(entry)


def reference(path, target, chapters, ids):
    url = urlsplit(target)
    if url.scheme:
        return target
    dest = (path.parent/url.path).resolve() if url.path else path
    if dest in chapters:
        name = dest.stem
        label = name + ('-' + url.fragment if url.fragment else '')
        if label not in ids:
            raise ValueError(f'Missing section {target} in {path.name}')
        return '#' + label
    if dest.name == 'ICESEE-user-manual.pdf':
        return '#README'
    if not dest.exists():
        raise ValueError(f'Broken link {path.name} -> {target}')
    return SITE + quote(dest.relative_to(ROOT).as_posix()) + ('#' + url.fragment if url.fragment else '')


def flowchart(source):
    """Lay out the nine-node mode diagrams, taking labels and edges from the chapter."""
    labels = dict(re.findall(r'([A-I])[\[{]"([^"]+)"[\]}]', source))
    edges = re.findall(r'([A-I])(?:[\[{]"[^"]+"[\]}])? --> *(?:\|(yes|no)\| )?([A-I])', source)
    if set(labels) != set('ABCDEFGHI') or len(edges) != len(source.splitlines())-1:
        raise ValueError('Review the new flow diagram before publication')
    parts = [r'\begin{center}\begin{tikzpicture}[stepbox/.style={rounded corners=2pt,fill=ice,'
             r'text=ink,text width=4.24cm,minimum height=1.68cm,inner sep=4pt,align=center,'
             r'font=\sffamily\fontsize{9}{10.6}\selectfont},'
             r'flow/.style={draw=teal,->,>=stealth,semithick,rounded corners=3pt}]']
    for i, name in enumerate('ABCFEDGHI'):
        x, y = i % 3 * 5.32, -(i // 3) * 2.45
        shade = ',fill=teal,text=white' if name in 'AI' else ''
        line = labels[name].replace('_', r'\_')
        parts.append(fr'\node[stepbox{shade}] ({name}) at ({x},{y}) {{{line}}};')
    for start, answer, end in edges:
        order = start + end
        # Route the branch around other nodes and the loop above the right-hand column.
        route = {'CF': r'(C.south west) -- ++(-.2,-.38) -| (F.north)',
                 'FI': (r'(F.west) -- ++(-.55,0) |- node[pos=.72,below]{no} '
                        r'([yshift=-.42cm]G.south) -| (I.south)'),
                 'IC': r'(I.east) -- ++(.44,0) |- (C.east)'}.get(order)
        label = fr'node[right]{{{answer}}}' if answer else ''
        parts.append(r'\draw[flow,font=\sffamily\footnotesize] ' +
                     (route or fr'({start}) -- {label} ({end})') + ';')
    return '\n'.join(parts + [r'\end{tikzpicture}\end{center}'])


def chapter_text():
    pages = {}
    ids = set()
    for name in CHAPTERS:
        path = BOOK/(name+'.md')
        source = path.read_text().replace(r'\[', '$$').replace(r'\]', '$$')
        document = json.loads(pandoc(source, 'gfm+tex_math_dollars', 'json'))
        for block in document['blocks']:
            if block['t'] == 'Header':
                level, attributes, _ = block['c']
                anchor = name + ('-' + attributes[0] if level > 1 else '')
                if anchor in ids:
                    raise ValueError(f'Duplicate heading {anchor}')
                attributes[0] = anchor
                ids.add(anchor)
        pages[path] = document
    for path, document in pages.items():
        for item in contents(document['blocks']):
            kind = item.get('t')
            if kind == 'Link':
                target = item['c'][-1]
                target[0] = reference(path, target[0], pages, ids)
            if kind == 'CodeBlock' and 'mermaid' in item['c'][0][1]:
                item.update(t='RawBlock', c=['latex', flowchart(item['c'][1])])
            if kind == 'Image':
                image = (path.parent/item['c'][-1][0]).resolve()
                if image.suffix == '.png' and image.with_suffix('.pdf').is_file():
                    image = image.with_suffix('.pdf')
                name = image.relative_to(ROOT).as_posix()
                if not image.is_file() or not re.fullmatch(r'[-\w./]+', name):
                    raise ValueError(f'Cannot include illustration {name}')
                item.update(t='RawInline', c=['latex', r'\includegraphics[width=\linewidth,'
                                               r'height=.54\textheight,keepaspectratio]{' + name + '}'])
            if kind == 'Code':
                code = item['c'][1]
                if 'ᵀ' in code or '⁻¹' in code:
                    formula = code.replace('ᵀ', r'^{\mathsf T}').replace('⁻¹', r'^{-1}')
                    item.update(t='Math', c=[{'t': 'InlineMath'}, formula])
                elif len(code) > 11 and not any(c in code for c in '\\#%$'):
                    chunks = [r'\nolinkurl{' + token + '}' for token in code.split()]
                    if all(x.count('{') == x.count('}') for x in chunks):
                        item.update(t='RawInline', c=['latex', ' '.join(chunks)])
        body = pandoc(json.dumps(document), 'json', 'latex')
        body = body.replace(r'\def\LTcaptype{none}', '')
        body = body.replace(r'\toprule\noalign{}', r'\toprule\noalign{}\rowcolor{ice}')
        body = body.replace(r'\begin{verbatim}', r'\begin{listing}').replace(r'\end{verbatim}', r'\end{listing}')
        body = re.sub(r'(?m)^(\\sub(?:sub)?section\{.*?)(?=\n\n(?:\{ %|\\begin\{listing\}))',
                      r'\\Needspace{11\\baselineskip}\n\1', body)
        yield re.sub(r'\\begin\{longtable\}\[\]\{@\{\}([lrc]+)@\{\}\}', table_start, body)


def table_start(match):
    n = len(match[1])
    widths = {2: [31, 69], 3: [25, 34, 41], 4: [34, 26, 20, 20],
              9: [11, 19]+[10]*7}.get(n, [100/n]*n)
    cells = ''.join(r'>{\raggedright\arraybackslash}p{\dimexpr' +
                    f'{width/100:.5f}' + r'\linewidth-2\tabcolsep\relax}' for width in widths)
    return r'\tabletext\begin{longtable}{' + cells + '}'


def build(work):
    content = '\n\n'.join(chapter_text())
    (work/'manual.tex').write_text((HERE/'layout.tex').read_text().replace('%BODY%', content))
    # Keep the compiled edition's date independent of the machine's clock.
    env = dict(os.environ, TZ='UTC', SOURCE_DATE_EPOCH='1798502400', FORCE_SOURCE_DATE='1')
    for _ in range(3):
        p = subprocess.run(['lualatex', '-halt-on-error', '-interaction=nonstopmode',
                            '-no-shell-escape', f'-output-directory={work}', str(work/'manual.tex')],
                           cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
        if p.returncode:
            raise RuntimeError(p.stdout[-1500:])
    log = (work/'manual.log').read_text()
    for message in ('undefined references', 'Missing character:', 'Overfull ', 'has been referenced but does not exist'):
        if message in log:
            raise RuntimeError(f'Check {message!r} in {work}/manual.log')
    out = BOOK/'ICESEE-user-manual.pdf'
    shutil.copyfile(work/'manual.pdf', out)
    print(f'Wrote {out}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, help='Keep TeX files in this build directory')
    args = parser.parse_args()
    if args.work:
        args.work.mkdir(parents=True, exist_ok=True)
        build(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory() as tmp:
            build(Path(tmp))
