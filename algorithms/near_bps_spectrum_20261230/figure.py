"""gap.svg from the spectra:  figure.py <directory> <out.svg>"""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from analyse import read, edges, primaries, cplx
S=read(sys.argv[1]); edges(S); primaries(S)
panels=[("No derivative, Θ = 9",[(0,9,1,'x')]),("No derivative, Θ = 10",[(0,10,2,'p'),(0,10,2,'m')]),("One derivative, Θ = 7",[(1,7,2,'p'),(1,7,2,'m')]),("One derivative, Θ = 8",[(1,8,1,'p'),(1,8,1,'m')])]
W,H,L,T,pw,ph,gx=1000,360,58,92,205,200,30; B,O,ink,mut,grid="#257de0","#f47230","#191919","#666666","#e4e4e4"; top=1.2
o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="system-ui,Helvetica,Arial,sans-serif"><rect width="{W}" height="{H}" fill="#ffffff"/>',
 f'<text x="{L}" y="24" font-size="16" font-weight="600" fill="{ink}">The lowest nonzero level comes down at the charges where BPS states sit</text>',
 f'<text x="{L}" y="44" font-size="12" fill="{mut}">Mean square root of the lowest one-loop energy of pairs (Y, Y+1), Konishi = 1. Grey: Y with BPS states at generic coupling, and their number.</text>',
 f'<circle cx="{L+6}" cy="62" r="4.5" fill="{B}"/><text x="{L+16}" y="66" font-size="12" fill="{ink}">generic Leigh–Strassler coupling</text><rect x="{L+218}" y="57.5" width="9" height="9" fill="{O}"/><text x="{L+233}" y="66" font-size="12" fill="{ink}">N = 4 point</text>']
for q,(title,keys) in enumerate(panels):
    x0=L+q*(pw+gx); g=[S[k].get("prim") or S[k]["E"] for k in keys]; z=[S[k].get("zprim") or S[k]["Z"] for k in keys]; I=[i for i in g[0] if cplx(i) and all(i in h for h in g)]
    Ys=sorted({Y for h in g for Y in h[I[0]]}); Ys=[Y for Y in Ys if any(len(h[I[0]].get(Y,[]))>=4 for h in g)]
    low=lambda i,Y:np.sqrt(min(h[i][Y][0] for h in g if i in h and len(h[i].get(Y,[]))))
    X=lambda y:x0+(y-Ys[0]+.35)/(Ys[-1]-Ys[0]+1.7)*pw; V=lambda e:T+ph*(1-e/top); lim=(Ys[0]-.1,Ys[-1]+1.1)
    bps={}
    for h in z:
        for Y,n in h[I[0]].items(): bps[Y]=bps.get(Y,0)+n
    o.append(f'<text x="{x0}" y="{T-10}" font-size="12.5" font-weight="600" fill="{ink}">{title}</text>')
    for Y,n in bps.items():
        if n and lim[0]<=Y<=lim[1]: a,b=X(Y-.22),X(Y+.22); o.append(f'<rect x="{a:.1f}" y="{T}" width="{b-a:.1f}" height="{ph}" fill="#ececec"/><text x="{(a+b)/2:.1f}" y="{T+13}" font-size="11.5" text-anchor="middle" fill="{ink}">{n}</text>')
    for e in (0,.4,.8,1.2): o.append(f'<line x1="{x0}" x2="{x0+pw}" y1="{V(e):.1f}" y2="{V(e):.1f}" stroke="{mut if e==0 else grid}" stroke-width="1"/>'+(f'<text x="{x0-7}" y="{V(e)+4:.1f}" font-size="11" text-anchor="end" fill="{mut}">{e:g}</text>' if q==0 else ''))
    for Y in range(Ys[0],Ys[-1]+2): o.append(f'<text x="{X(Y):.1f}" y="{T+ph+16}" font-size="11" text-anchor="middle" fill="{mut}">{Y}</text>')
    ser=[(O,[(Y,low(0,Y)) for Y in Ys],0),(B,[(Y,np.mean([low(i,Y) for i in I])) for Y in Ys],1)]
    for col,p,c in ser:
        p=[(X(Y+.5),V(min(e,top))) for Y,e in p]; o.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="'+' '.join(f'{a:.1f},{b:.1f}' for a,b in p)+'"/>')
        for a,b in p: o.append(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="4.5" fill="{col}" stroke="#ffffff" stroke-width="2"/>' if c else f'<rect x="{a-4.5:.1f}" y="{b-4.5:.1f}" width="9" height="9" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
    print(title,"couplings",len(I),"BPS",bps,[ (Y,round(float(np.mean([low(i,Y) for i in I])),3),round(float(low(0,Y)),3)) for Y in Ys])
o.append(f'<text x="{L+2*pw+1.5*gx:.0f}" y="{T+ph+40}" font-size="12" text-anchor="middle" fill="{mut}">Number of letters Y (points lie between the two members of a pair)</text></svg>')
open(sys.argv[2],"w").write("\n".join(o))
