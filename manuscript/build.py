"""Typeset the paper, including the three vector illustrations."""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import os

import typst
import reportlab
from pypdf import PdfReader
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'paper' / 'Archuleta-Fourier-Entropy-Influence.pdf'
FONTS = Path(reportlab.__file__).parent / 'fonts'
for font in ['Vera', 'VeraBd']:
    pdfmetrics.registerFont(TTFont(font, str(FONTS / (font + '.ttf'))))

ink, teal, copper, slate, fog, tint, light = [
    HexColor('#' + s) for s in ['112f40','006f69','bc4928','516c78','cbdcdb','eff7f5','ffffff']
]

def page(name, height):
    c = Canvas(name + '.pdf', pagesize=(496, height), invariant=1,
               initialFontName='Vera', initialFontSize=8, pageCompression=1)
    c.setLineJoin(1)
    c.setLineCap(1)
    return c

def text(c,x,y,s,color=slate,size=8,bold=False,align='left'):
    c.setFillColor(color)
    c.setFont('VeraBd' if bold else 'Vera',size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,y,s)

def line(c,x,y,X,Y,color=fog,width=.65):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x,y,X,Y)

def dot(c,x,y,color,r=3,fill=light):
    c.setStrokeColor(color)
    c.setFillColor(fill)
    c.setLineWidth(1.4)
    c.circle(x,y,r,stroke=1,fill=1)

def cover():
    c = page('cube',205)
    text(c,0,193,'01   /   CHANGING EDGES',teal,8,True)
    text(c,264,193,'02   /   FOURIER MASS',teal,8,True)
    line(c,0,182,215,182)
    line(c,264,182,495,182)
    # The two low vertices are 000 and 001. The slanted edges flip bit 2.
    pos = [(38+104*(j&1)+44*((j>>1)&1),50+34*((j>>1)&1)+76*(j>>2)) for j in range(8)]
    for k in [2,1,4]:
        for j,(x,y) in enumerate(pos):
            if j&k: continue
            X,Y=pos[j+k]
            color,width=(teal,3.2) if j==0 and k==1 else ((copper,2.15) if j<=1 else (slate,1))
            line(c,x,y,X,Y,color,width)
    for j,(x,y) in enumerate(pos):
        dot(c,x,y,teal if j<2 else ink,4.5,teal if j<2 else light)
        text(c,x+(-9 if not j&1 else 9),y-3,format(j,'03b'),ink,8.3,True,'left' if j&1 else 'right')
    line(c,225,106,246,106,teal,1.3)
    for y in [102,110]:line(c,241,y,246,106,teal,1.3)
    left, right = 285,494
    for y,t in [(50,'0'),(102,'⅛'),(154,'¼')]:
        line(c,left,y,right,y,fog,1)
        text(c,278,y-3,{'⅛':'1/8','¼':'1/4'}.get(t,t),slate,8,False,'right')
    for j in range(8):
        x=left+13+26*j
        if j%2==0:
            c.setFillColor(teal)
            c.rect(x-7.5,50,15,104,fill=1,stroke=0)
        else:dot(c,x,50,slate,1.65,light)
        text(c,x,35,format(j,'03b'),ink,7.7,False,'center')
    line(c,0,11,14,11,copper,2.2)
    text(c,21,8,'Boundary',slate,8.4)
    line(c,91,11,105,11,teal,3.0)
    text(c,112,8,'Internal edge',slate,8.4)
    text(c,390,8,'Frequency mask',slate,8.4,False,'center')
    c.save()

def omega(r):
    # Integrate the two scalar logarithms over the first coordinate.
    if not r: return 0.0
    def A(v):return v*v*(math.log(v)/2-.25) if v else 0.0
    def B(v):return v**3*(math.log(v*v)-2/3)/3 if v else 0.0
    return 1.5*((A((r+1)**2)-A((r-1)**2))/(4*r)-(B(r+1)-B(r-1))/2)-1/3

def plot():
    c=page('price',155)
    X=lambda r:18+105*r
    Y=lambda s:20+41*s
    for j in range(4):
        line(c,X(0),Y(j),X(3),Y(j))
        text(c,10,Y(j)-2.5,str(j),slate,8,False,'right')
        text(c,X(j),6,str(j),slate,8,False,'center')
    text(c,344,6,'r',ink,8,True)
    for f,color,dash in [(lambda r:math.log1p(r*r),copper,[3.2,2]),(omega,teal,[])]:
        c.setDash(dash)
        path=c.beginPath()
        for i in range(301):
            r=i/100
            (path.lineTo if i else path.moveTo)(X(r),Y(f(r)))
        c.setLineWidth(1.85)
        c.setStrokeColor(color)
        c.drawPath(path)
    dot(c,X(1),Y(omega(1)),teal,3.25)
    line(c,X(1)+3,Y(omega(1))+4,145,86,slate)
    text(c,149,85,'r = 1',ink,8.5,True)
    for y,color,s in [(121,teal,'Ball average'),(98,copper,'Lower bound')]:
        if color==copper:c.setDash([3.2,2])
        line(c,362,y,386,y,color,2)
        c.setDash([])
        text(c,394,y-3,s,ink,9,True)
    line(c,362,80,495,80)
    text(c,362,62,'Both weights grow',slate,8.8)
    text(c,362,48,'logarithmically as the',slate,8.8)
    text(c,362,34,'ratio increases.',slate,8.8)
    c.save()

def limits():
    c=page('limits',119)
    for x,s in [(0,'ORDER OF OPERATIONS'),(257,'RETENTION'),(393,'AMPLITUDE')]:
        text(c,x,106,s,teal,7.8,True)
    line(c,0,96,495,96)
    for y,a,b,p in [(74,'Supremum','Limit','C'),(29,'Limit','Supremum','2 ln 2')]:
        text(c,0,y-3,a,ink,9.6,True)
        text(c,0,y-16,('over dimensions' if a=='Supremum' else 'of the cutoff'),slate,8.2)
        line(c,99,y-4,120,y-4,teal,1.3)
        for d in [-4,4]:line(c,115,y-4+d,120,y-4,teal,1.3)
        text(c,137,y-3,b,ink,9.6,True)
        text(c,137,y-16,('over dimensions' if b=='Supremum' else 'of the cutoff'),slate,8.2)
        text(c,284,y-9,'W',teal,13,True,'center')
        text(c,420,y-9,p,ink if p=='C' else copper,13 if p=='C' else 10,True,'center')
    line(c,0,47,495,47)
    c.save()

def main():
    os.chdir(HERE)
    OUT.parent.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=HERE) as tmp:
        os.chdir(tmp)
        cover()
        plot()
        limits()
        Path('article.typ').write_bytes((HERE/'article.typ').read_bytes())
        try:
            typst.compile('article.typ',output=str(OUT),root='.',font_paths=[str(FONTS)])
        except typst.TypstError as exc:
            print(getattr(exc,'diagnostic',str(exc)))
            raise SystemExit(1)
        os.chdir(HERE)
    pdf=PdfReader(OUT)
    print(len(pdf.pages),'pages')
    for n,p in enumerate(pdf.pages,1):
        txt=p.extract_text()
        print(n,len(txt),' '.join(txt.split())[-88:])

if __name__=='__main__':
    main()
