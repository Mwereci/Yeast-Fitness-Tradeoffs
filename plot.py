from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
import csv
root=Path(__file__).parent
data=list(csv.reader(open(root/'all_results/curves.csv')))
im=Image.new('RGB',(1600,690),'white');d=ImageDraw.Draw(im);from draw_charts import font;f=font(34)
def label(x,y,t,c='black'):d.text((x,y),str(t),font=f,fill=c,anchor='mm')
def X(i):return 150+(i-1)*34
def Y(y):return 570-500*y
for n in [0,20,40,60,80,90,100]:
 y=Y(n/100);d.line((150,y,X(36),y),'#cccccc' if n!=90 else '#777777',3);label(89,y,str(n)+'%')
for i in [1,5,10,15,20,25,30,36]:label(X(i),607,i)
label(750,660,'Components retained');label(300,27,'Cumulative variance explained')
for j,c in enumerate(['#18478c','#ba491c','#147859','#804293','#825a0b'],1):
 pts=[(X(i),Y(float(r[j]))) for i,r in enumerate(data[1:37],1) if r[j]]
 d.line(pts,c,6);y=120+j*69;d.line((1390,y,1460,y),c,6);label(1510,y,data[0][j])
 for i,(a,b) in enumerate(pts):
  if i%3==1:d.regular_polygon((a,b,9),j+2,fill=c)
im.save(root/'all_results/fig3_variance.png')

