"""Verify published file digests, internal links, text operators and the closing illustration."""
import hashlib
from pathlib import Path
import re
import subprocess

import pymupdf
from PIL import Image
from pypdf import PdfReader

REPO = Path(__file__).resolve().parents[3]
PAPER = REPO / 'The-Unified-Field-of-Reality.pdf'
SYMBOL = '\ue000'


def check_publication():
    digests = {}
    for line in (REPO/'SHA256SUMS').read_text().splitlines():
        digest, path = line.split('  ',1)
        if path in digests or hashlib.sha256((REPO/path).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'Invalid release digest for {path}')
        digests[path] = digest
    if (REPO/'.git').exists():
        files = subprocess.check_output(['git','-C',str(REPO),'ls-files','-z']).decode().split('\0')
        assert set(files)-{'','SHA256SUMS'} == set(digests)
    unified = REPO/'research/unified'
    for doc in [REPO/'README.md', REPO/'EVIDENCE.md', REPO/'REPRODUCE.md',
                REPO/'research/archive/README.md',*unified.rglob('*.md')]:
        for link in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
            if ':' not in link and not link.startswith('#'):
                assert (doc.parent/link.split('#')[0]).exists(), (doc,link)
    assert (unified/'notation/LV.txt').read_bytes()==SYMBOL.encode('utf-8')
    archive = REPO/'research/archive/Anchored-Information-and-Emergent-Geometry.pdf'
    surface = Image.open(unified/'figures/einstein-chalkboard.png').convert('RGB')
    recorded = PdfReader(archive).pages[-1].images[0].image.convert('RGB')
    final = PdfReader(PAPER)
    printed = final.pages[-1].images[0].image.convert('RGB')
    assert surface.size==recorded.size==printed.size==(1536,1024)
    assert surface.tobytes()==recorded.tobytes()==printed.tobytes()
    manual = PdfReader(unified/'apparatus/bench-manual.pdf')
    assert 'Midpoint Spring Bench Manual' in manual.metadata.title
    assert 'Bench record' in manual.pages[-1].extract_text()
    for page in manual.pages:
        for annotation in page.get('/Annots', []):
            action = annotation.get_object().get('/A',{})
            url = action.get('/URI','')
            if 'github.com/LoganVoss/' in url:
                prefix='https://github.com/LoganVoss/The-Unified-Field-of-Reality/blob/main/'
                assert url.startswith(prefix) and (REPO/url[len(prefix):].split('#')[0]).exists(),url
    counts = [page.extract_text().count(SYMBOL) for page in final.pages]
    with pymupdf.open(PAPER) as pdf:
        assert 'The Unified Field of Reality by Logan Voss' == pdf.metadata['title']
        assert pdf.metadata['author']=='Logan Voss'
        assert counts==[page.get_text().count(SYMBOL) for page in pdf]
        assert counts[0] and sum(n>0 for n in counts)>=7 and sum(counts)>=25
        full_text=' '.join(page.get_text() for page in pdf)
        assert '??' not in full_text and 'This article integrates' not in full_text
        assert len(pdf.get_toc())>=16 and 'imagined' in pdf[-1].get_text().lower()
        for page in pdf:
            for link in page.get_links():
                if link['kind']==pymupdf.LINK_GOTO:
                    assert 0<=link['page']<len(pdf)
                uri=link.get('uri','')
                if 'github.com/LoganVoss/' in uri:
                    assert 'github.com/LoganVoss/The-Unified-Field-of-Reality' in uri,uri
                    target=re.search('/(?:tree|blob)/main/([^#?]+)',uri)
                    if target: assert (REPO/target[1]).exists(),uri
        print(f'{len(digests)} release digests, {len(pdf)} manuscript pages, '
              f'{sum(counts)} Unicode operators on {sum(bool(n) for n in counts)} pages, '
              f'{sum(len(p.get_links()) for p in pdf)} PDF links and pixel-identical closing artwork.')


if __name__=='__main__':
    check_publication()
