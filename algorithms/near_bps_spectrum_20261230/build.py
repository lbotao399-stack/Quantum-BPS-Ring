"""Write the matrices of one block:  build.py <binary> <outdir> nd Theta c s par Y0 Y1 [maxlen]"""
import sys, subprocess, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from count import singlets, blocks
b,out=sys.argv[1:3]; nd,T,c,s,par,Y0,Y1=map(int,sys.argv[3:10]); ml=sys.argv[10] if len(sys.argv)>10 else "6"
N=singlets(Y1,T,nd); K=[]
for Y in range(Y0,Y1+1): n=blocks(N,Y,T,0)[c]; K.append(str(int(n*(.6 if par else 1.05))+20))
name=f"{out}/n{nd}T{T}c{c}{'pm'[par<0] if par else 'x'}"
subprocess.run([b,str(T),str(Y0),str(Y1),str(c),str(s),str(par),ml,"1",str(max(30000,30*int(max(K,key=int)))),name]+K,check=True,env={**os.environ,"ND":str(nd)})
