"""Prepare printable vector figures from the illustrative section samples."""
import json,math
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
root=Path(__file__).resolve().parent
data=json.loads((root/'plots.json').read_text())
ink='#18344A';slate='#476376';teal='#006E69';red='#B43F22';edge='#B2C8CA';pale='#F0F6F5';light='#FDF2ED';white='#FFFFFF'
def begin(stem,h):
    c=canvas.Canvas(str(root/(stem+'.pdf')),pagesize=(500,h),invariant=1)
    c.setTitle('Eight-body research figure')
    return c
def text(x,y,t,sz=9,col=ink,bold=False,a='center'):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',sz)
    c.setFillColor(HexColor(col))
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[a](x,y,t)
def dot(x,y,r,fill,stroke=None,w=1):
    c.setLineWidth(w);c.setFillColor(HexColor(fill))
    if stroke:c.setStrokeColor(HexColor(stroke))
    c.circle(x,y,r,fill=1,stroke=int(bool(stroke)))
def line(x,y,u,v,col=edge,w=.5):
    c.setStrokeColor(HexColor(col));c.setLineWidth(w);c.line(x,y,u,v)
c=begin('shapes',164)
for j,(x0,x) in enumerate(zip([78,250,422],data['shapes'])):
    c.setFillColor(HexColor(pale if j!=1 else light))
    c.rect(x0-77,1,154,161,fill=1,stroke=0)
    points=[(x0-10+35*x[t],94+35*x[t+1]) for t in range(0,16,2)]
    for a,b in [(0,1),(1,4),(4,6),(6,5),(5,0)]:line(*points[a],*points[b],edge,.8)
    if j==2:
        c.setDash(3.2,2.3)
        line(x0-65,94,x0+65,94,slate,.65)
        c.setDash()
    for i,(a,b) in enumerate(points):
        if i in data['heavy']:
            dot(a,b,6.45,white,red,1.15)
            dot(a,b,3.85,red)
        else:dot(a,b,3.85,teal)
    text(x0,20,['Shape 9','Shared shape','Shape 14'][j],10,red if j==1 else ink,True)
    text(x0,8,['Equal masses','Three heavier bodies','Equal masses'][j],8.5,slate)
for x0,sign in [(164,1),(336,-1)]:
    line(x0-13,92,x0+13,92,ink,1.25)
    for dy in (-4,4):line(x0+13*sign,92,x0+8*sign,92+dy,ink,1.25)
c.showPage();c.save()
c=begin('section',216)
def X(u):return 34+(u+.28)*454/.56
def Y(a):return 33+(a+5)*14.3
z=data['turn']
c.setFillColor(HexColor(light))
c.rect(X(.06),Y(-5),X(.17)-X(.06),Y(6)-Y(-5),fill=1,stroke=0)
for i in [-4,-2,0,2,4,6]:
    line(34,Y(i),488,Y(i),slate if i==0 else edge,.95 if i==0 else .4)
    text(25,Y(i)-3,str(i),9,slate,a='right')
for t in [-.28,-.21,-.14,-.07,0,.07,.14,.21,.28]:
    line(X(t),Y(-5),X(t),Y(-5)-3,edge)
    text(X(t),20,('%.2f'%t if t else '0'),8.9,slate)
text(254,4,'Section coordinate s',9,ink)
text(7,204,'Residual  x  1000',9,ink,True,'left')
for x,t,col in [(180,'Equal masses',teal),(307,'At the critical mass pattern',red)]:
    line(x,207,x+18,207,col,2)
    text(x+23,204,t,9,col,True,'left')
for k,color in [(1,teal),(2,red)]:
    p=c.beginPath()
    for j,row in enumerate(data['curves']):
        (p.moveTo if j==0 else p.lineTo)(X(row[0]),Y(row[k]))
    c.setLineWidth(1.9);c.setStrokeColor(HexColor(color));c.drawPath(p)
for s in (-.206332,0,.206332):dot(X(s),Y(0),3.35,white,teal,1.65)
dot(X(z),Y(0),3.35,white,red,1.65)
line(X(z),Y(0)+5,X(z)+5,Y(0)+36,red,.8)
text(X(z)+7,Y(0)+40,'Double zero',9,red,True)
text(X(.115),Y(-3.42),'Convex window',8,red)
c.showPage();c.save()
