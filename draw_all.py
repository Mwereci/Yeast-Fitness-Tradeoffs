"""Create reproducible figures from all_results CSVs; no external artwork."""
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from draw_charts import font,label,gradient
ROOT=Path(__file__).parent/'all_results'
COLORS=['#166788','#D7792B','#367B50','#963B69','#535AA0']

def heatmaps():
    art=Image.new('RGB',(1510,1030),'white'); d=ImageDraw.Draw(art)
    data=pd.read_csv(ROOT/'summary.csv');
    for index,key in enumerate('ABCDE'):
        cx=[45,540,1035,292,787][index]; cy=20 if index<3 else 513
        corr=pd.read_csv(ROOT/f'{key}_all_2_spearman.csv',index_col=0).to_numpy(); tree=pd.read_csv(ROOT/f'{key}_all_2_tree.csv'); n=len(corr)
        nodes={n+i:(int(r.left),int(r.right),r.distance) for i,r in tree.iterrows()}
        def leaves(i):
            if i<n:return [i]
            a,b,_=nodes[i];return leaves(a)+leaves(b)
        root=2*n-2; order=leaves(root); split=len(leaves(nodes[root][0])); vals=corr[np.ix_(order,order)]; size=370; left=cx+25;top=cy+95
        label(d,(cx+25,cy),f'{key}. {n} conditions',33,bold=True)
        # rasterize exact matrix to equal-sized square without smoothing
        rgb=np.array([[gradient(v) for v in row] for row in vals],dtype=np.uint8); img=Image.fromarray(rgb).resize((size,size),Image.Resampling.NEAREST);art.paste(img,(left,top))
        points={j:(left+(i+.5)*size/n,top-5) for i,j in enumerate(order)}
        h=max(tree.distance.max(),1e-9)
        for node,(a,b,height) in nodes.items():
            x1,y1=points[a]; x2,y2=points[b]; y=top-5-height/h*57;d.line([(x1,y1),(x1,y),(x2,y),(x2,y2)],fill='#293338',width=1);points[node]=((x1+x2)/2,y)
        s=round(size*split/n)
        for start,end in [(0,s),(s,size)]:d.rectangle((left+start,top+start,left+end-1,top+end-1),outline='#152027',width=2)
        label(d,(left+size/2,top+size+9),f'{split} + {n-split}',24,anchor='ma')
    for i,value in enumerate(np.linspace(1,-1,180)):
        d.rectangle((1460,525+i*2,1480,527+i*2),fill=gradient(value))
    for txt,y in [('1',525),('0',704),('-1',884)]: label(d,(1450,y),txt,25,anchor='rm')
    art.save(ROOT/'fig1_heatmaps.png')

def sensitivity():
    s=pd.read_csv(ROOT/'summary.csv'); s=s[s.lineage=='all']; ranks=['2','3','5','10','full']; art=Image.new('RGB',(1510,630),'white');d=ImageDraw.Draw(art)
    for i,key in enumerate('ABCDE'):
        x=420+i*141;d.line((x,37,x+45,37),fill=COLORS[i],width=5);label(d,(x+54,37),key,27,anchor='lm')
    def panel(x,title,field,lo,hi,ticks,get):
        label(d,(x+10,83),title,34,bold=True); L=x+88;R=x+690;T=142;B=492
        def y(v):return B-(v-lo)/(hi-lo)*(B-T)
        for tick in ticks:
            yy=y(tick);d.line((L,yy,R,yy),fill='#CFD7DA',width=2);label(d,(L-12,yy),f'{tick:g}',25,anchor='rm')
        if field=='between_median':d.line((L,y(0),R,y(0)),fill='#8A9296',width=3)
        xs=np.linspace(L+12,R-12,5)
        for xp,rank in zip(xs,ranks):label(d,(xp,B+19),'All' if rank=='full' else rank,26,anchor='ma')
        for i,key in enumerate('ABCDE'):
            q=s[s.dataset==key].set_index('rank').loc[ranks]; v=get(q); p=[(xp,y(a)) for xp,a in zip(xs,v)]; d.line(p,fill=COLORS[i],width=4)
            for xp,yp in p:d.ellipse((xp-5,yp-5,xp+5,yp+5),fill=COLORS[i])
        label(d,((L+R)/2,B+66),'SVD components retained',29,anchor='ma')
    panel(15,'A. Between-group median rho','between_median',-.9,.5,[-.8,-.4,0,.4],lambda q:q.between_median)
    panel(785,'B. Negative between-group pairs (%)','negative_fraction',0,100,[0,25,50,75,100],lambda q:q.negative_fraction*100)
    art.save(ROOT/'fig2_sensitivity.png')

def lineage():
    q=pd.read_csv(ROOT/'balanced_summary.csv');art=Image.new('RGB',(1510,660),'white'); d=ImageDraw.Draw(art)
    colors={'dom':'#26708D','unassigned':'#D0793B','wild':'#6A3F82'}
    for idx,g in enumerate(colors):
        x=380+idx*275; d.rectangle((x,25,x+30,50),fill=colors[g]);label(d,(x+40,38),g,28,anchor='lm')
    for idx,key in enumerate('AB'):
        x=20+idx*760;L=x+95;R=x+690;T=117;B=530
        label(d,(x+15,77),f'{key}. Equal-size comparison (n={52 if key=="A" else 58})',31,bold=True)
        def y(v):return B-v*(B-T)
        for tick in [0,.25,.5,.75,1]:
            yy=y(tick);d.line((L,yy,R,yy),fill='#D9E2E5',width=2);label(d,(L-12,yy),str(round(tick*100)),26,anchor='rm')
        for j,rank in enumerate(['2','full']):
            xc=L+150+j*290
            for i,g in enumerate(colors):
                r=q[(q.dataset==key)&(q.lineage==g)&(q['rank']==rank)].iloc[0]; xp=xc+(i-1)*69; yy=y(r.negative_median);low=y(r.negative_p05);high=y(r.negative_p95)
                if g!='wild':
                    d.line((xp,low,xp,high),fill=colors[g],width=4);d.line((xp-12,low,xp+12,low),fill=colors[g],width=3);d.line((xp-12,high,xp+12,high),fill=colors[g],width=3)
                d.ellipse((xp-8,yy-8,xp+8,yy+8),fill=colors[g]);
            label(d,(xc,B+24),'2 components' if rank=='2' else 'All components',26,anchor='ma')
        label(d,((L+R)/2,B+69),'SVD reconstruction',28,anchor='ma')
    art.save(ROOT/'fig4_lineage.png')
if __name__=='__main__':heatmaps();sensitivity();lineage()

