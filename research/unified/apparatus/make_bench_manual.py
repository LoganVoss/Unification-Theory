"""Build bench-manual.pdf from the two local Markdown sources and design drawing.

Python 3.10+, ReportLab, Matplotlib (bundled DejaVu fonts) and Pillow.
Run from any directory. No network calls or instrument data are used.
"""
import re
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

from matplotlib import get_data_path
from PIL import Image
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle

BASE = Path(__file__).resolve().parent
TITLE = "The Unified Field of Reality · Midpoint Spring Bench Manual"
ROOT = "https://github.com/LoganVoss/The-Unified-Field-of-Reality/blob/main/research/unified/"
WIDTH, HEIGHT = letter
EDGE = 42
TEXT = WIDTH - 2 * EDGE
TEAL, INK, MUTED = "#156357", "#172923", "#4a5d56"
RULE, PALE = "#9eafa8", "#eaf2ed"


def source_sections(text):
    blocks = re.split(r"^## (.+)$", text, flags=re.M)
    return blocks[0].strip().splitlines(), dict(zip(blocks[1::2], blocks[2::2]))


def inline(s):
    s = escape(s).replace("𝑤", "<sub>w</sub>")
    for symbol, derivative in (("q̈", "(d²q/dt²)"), ("q̇", "(dq/dt)"),
                               ("s̈", "(d²s/dt²)"), ("ṡ", "(ds/dt)"),
                               ("Ẅ", "Ẅ"), ("θ̈", "(d²θ/dt²)")):
        s = s.replace(symbol, derivative)
    def url(match):
        label, target = match.groups()
        if target == "RUN-SHEET.md":
            return '<link href="#run-sheet" color="%s">%s</link>' % (TEAL,label)
        if not target.startswith("http"):
            target = ROOT + (target[3:] if target.startswith("../") else "apparatus/"+target)
        return '<link href=%s color="%s">%s</link>' % (quoteattr(target),TEAL,label)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)",url,s)
    s = re.sub(r"\*\*(.*?)\*\*",r"<b>\1</b>",s)
    s = re.sub(r"(?<![\w*])\*([^*]+?)\*(?!\w)",r"<i>\1</i>",s)
    return re.sub(r"`([^`]+)`",r'<font name="Mono" size="9">\1</font>',s)


def style(font="Sans",size=10.35,leading=15,color=INK):
    return ParagraphStyle("bench",fontName=font,fontSize=size,leading=leading,
                          textColor=colors.HexColor(color),splitLongWords=True)


class Manual:
    def __init__(self):
        fonts=Path(get_data_path())/"fonts/ttf"
        for name,file in [("Sans","DejaVuSans"),("SansB","DejaVuSans-Bold"),
                          ("SansI","DejaVuSans-Oblique"),("Serif","DejaVuSerif"),
                          ("Mono","DejaVuSansMono")]:
            pdfmetrics.registerFont(TTFont(name,str(fonts/(file+".ttf"))))
        pdfmetrics.registerFontFamily("Sans",normal="Sans",bold="SansB",italic="SansI")
        self.c=canvas.Canvas(str(BASE/"bench-manual.pdf"),pagesize=letter,invariant=1,pageCompression=1)
        self.c.setTitle(TITLE)
        self.c.setAuthor("Logan Voss")
        self.c.setCreator("Logan Voss · Bench manual build")
        self.c.setSubject("Construction, calibration, release-work measurement and bench record")
        self.n=0

    def page(self,name,bookmark):
        if self.n:self.finish()
        self.n+=1
        self.y=HEIGHT-51
        c=self.c
        c.bookmarkPage(bookmark)
        c.addOutlineEntry(name,bookmark)
        c.setFillColor(colors.HexColor(TEAL));c.setFont("SansB",8.1)
        c.drawString(EDGE,self.y+15,"THE UNIFIED FIELD OF REALITY")
        c.setFillColor(colors.HexColor(MUTED));c.setFont("Sans",8.1)
        c.drawRightString(WIDTH-EDGE,self.y+15,"MIDPOINT SPRING  /  BENCH MANUAL")
        c.setStrokeColor(colors.HexColor(RULE));c.setLineWidth(.6)
        c.line(EDGE,self.y+6,WIDTH-EDGE,self.y+6)
        self.y-=13

    def finish(self):
        if self.y<38:raise ValueError(f"Page {self.n} overflows to y={self.y:.1f}")
        c=self.c;c.setStrokeColor(colors.HexColor(RULE));c.line(EDGE,31,WIDTH-EDGE,31)
        c.setFont("Sans",7.8);c.setFillColor(colors.HexColor(MUTED))
        c.drawString(EDGE,19,"Logan Voss")
        c.drawRightString(WIDTH-EDGE,19,str(self.n));c.showPage()

    def para(self,s,st=None,gap=8,left=0):
        p=Paragraph(inline(s),st or style())
        _,h=p.wrap(TEXT-left,HEIGHT)
        self.y-=h;p.drawOn(self.c,EDGE+left,self.y);self.y-=gap

    def head(self,title):
        self.para(title,style("Serif",23,28),gap=14)

    def item(self,line,st=None):
        number,content=line.split(". ",1)
        self.c.setFont("SansB",9);self.c.setFillColor(colors.HexColor(TEAL))
        self.c.drawString(EDGE,self.y-11,number+".")
        self.para(content,st=st,left=22,gap=11)

    def parameters(self,lines):
        rows=[[Paragraph(inline(cell.strip()),style("SansB" if i==0 else "Sans",8.4,11))
               for cell in line.strip("|").split("|")] for i,line in enumerate(lines) if "---" not in line]
        table=Table(rows,colWidths=(TEXT*.51,TEXT*.49))
        table.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),colors.HexColor(PALE)),
                                   ("LINEBELOW",(0,0),(-1,-1),.4,colors.HexColor(RULE)),
                                   ("VALIGN",(0,0),(-1,-1),"TOP"),
                                   ("TOPPADDING",(0,0),(-1,-1),2),("BOTTOMPADDING",(0,0),(-1,-1),2)]))
        _,h=table.wrap(TEXT,HEIGHT);self.y-=h;table.drawOn(self.c,EDGE,self.y);self.y-=9

    def form_group(self,title,labels):
        self.para(title,style("SansB",8.7,10,TEAL),gap=2)
        colw=TEXT/len(labels);label_height=0;parts=[]
        for label in labels:
            p=Paragraph(escape(label.strip()),style("Sans",7.8,9.4))
            _,h=p.wrap(colw-8,70);label_height=max(h,label_height);parts.append((p,h))
        for i,(p,h) in enumerate(parts):
            x=EDGE+i*colw
            p.drawOn(self.c,x,self.y-h)
            self.c.setStrokeColor(colors.HexColor(RULE))
            self.c.line(x,self.y-label_height-16,x+colw-8,self.y-label_height-16)
        self.y-=label_height+22


def build():
    pre,sections=source_sections((BASE/"ASSEMBLY.md").read_text())
    sheet=(BASE/"RUN-SHEET.md").read_text()
    mech,ideal,cal,work,release=[sections[key].strip().splitlines() for key in
        ["Mechanical arrangement","Ideal force law and operating values","Calibration before a release",
         "Work at successive crossings","Physical release and recorded evidence"]]
    steps=[v for v in mech if re.match(r"\d+\. ",v)]
    cal_steps=[v for v in cal if re.match(r"\d+\. ",v)]
    m=Manual()
    m.page("Title, design drawing and operating values","overview")
    m.para("The Unified Field of Reality",style("Serif",25,30),gap=0)
    m.para("Midpoint Spring Bench Manual",style("Serif",26,32),gap=3)
    m.para("Logan Voss",style("SansB",10,13,TEAL),gap=11)
    for line in pre:
        if line and not line.startswith("#"):m.para(line,style(size=9,leading=12.5),gap=6)
    image=BASE/"passive_multiplier.png"
    w,h=Image.open(image).size
    m.y-=TEXT*h/w;m.c.drawImage(str(image),EDGE,m.y,width=TEXT,height=TEXT*h/w,mask="auto");m.y-=6
    m.parameters([v for v in ideal if v.startswith("|")])
    m.para(ideal[-1],style(size=8.8,leading=12),gap=0)
    m.page("Mechanical arrangement","build")
    m.head("Mechanical arrangement")
    for line in steps[:3]:m.item(line)
    m.page("Springs, instrumentation and force law","build2")
    m.head("Springs and instrumentation")
    for line in steps[3:]:m.item(line)
    m.para(mech[-1],style(size=9.3,leading=13.2))
    m.para("Ideal force law",style("Serif",16,20),gap=4)
    m.para(ideal[0])
    m.page("Calibration: force scale, springs and drag","cal1")
    m.head("Calibration before a release")
    for line in cal_steps[:2]:m.item(line)
    m.page("Calibration: kinematics, coupling and inertia","cal2")
    m.head("Loaded calibration")
    for line in cal_steps[2:]:m.item(line,style(size=9.6,leading=13.4))
    m.page("Work at successive crossings","work")
    m.head("Work at successive crossings")
    in_code=False
    for line in work:
        if line==chr(96)*3:
            in_code=not in_code
            if not in_code:m.y-=7
        elif not line:continue
        elif in_code:m.para(line,style("Sans",9.6,14,TEAL),gap=0,left=10)
        elif line.startswith("- "):m.para("• "+line[2:],style(size=9.55,leading=13.6),gap=6)
        else:m.para(line,style(size=9.55,leading=13.6),gap=7)
    m.page("Physical release and recorded evidence","release")
    m.head("Physical release and recorded evidence")
    for line in release:
        if line.startswith("- "):m.para("• "+line[2:],style(size=9.55,leading=13.5),gap=8)
    m.c.bookmarkPage("ledger");m.para("Ledger handoff",style("Serif",15,19),gap=5)
    ledger=sheet.split("**Ledger handoff.**",1)[1].split("**Disposition.**",1)[0]
    for line in ledger.strip().splitlines():
        if line.strip():m.para(line.strip(),style("Mono",8.3,11) if line.startswith("    ") else style(size=8.9,leading=12),gap=4)
    # The writable rows follow the signed source sheet. Move its explanatory
    # ledger notes to the preceding page to preserve handwriting space.
    m.page("Passive release: bench record","run-sheet");m.head("Passive release  |  Bench record")
    m.para("One sheet per attempted release. Enter a value or a signed, dated record ID.",style(size=9,leading=12),gap=7)
    m.form_group("Attempt",["Operator","UTC start","Blind run ID","Repeat ___ of ___"])
    for line in sheet.splitlines():
        if not line.startswith("|") or "Before release" in line or "---" in line:continue
        title,values=[v.strip() for v in line.strip("|").split("|")]
        m.form_group(title,[v.strip() for v in values.split("______") if v.strip()])
    m.form_group("After acquisition",["Release X/W and velocities","Peak travel / speed / port force","Stop, gap, clipping, dropout or drift flags and times"])
    m.form_group("Archive",["Untrimmed raw IDs + SHA-256 manifest","Gap / trigger sidecar IDs","Analysis-input and result hashes or manifest ID"])
    m.form_group("Disposition",["Valid pass / valid fail / inconclusive / invalid","First failed gate, reason and time","Reviewer","Replacement ID"])
    m.para("Retain the original ID, pretrigger, files and failed attempts. Unblind after recording the disposition.",
           style(size=8.3,leading=11),gap=0)
    m.finish();m.c.save()


if __name__=="__main__":
    build()
