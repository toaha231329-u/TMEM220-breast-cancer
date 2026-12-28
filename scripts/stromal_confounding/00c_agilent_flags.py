import tarfile,gzip,sys,re
from concurrent.futures import ProcessPoolExecutor as P
g,tar=sys.argv[1:3]; probes=set(sys.argv[3:])
def one(a):
  n,b=a; h=None;out=[]
  if n.startswith('GPL') :return out
  for l in gzip.decompress(b).decode('latin1').split('\n'):
    if l.startswith('FEATURES'):h=l.rstrip('\r').split('\t');continue
    if h and l.startswith('DATA'):
      if not any(p in l for p in probes):continue
      r=dict(zip(h,l.rstrip('\r').split('\t')))
      if r.get('ProbeName')in probes:out.append((n.split('_')[0],r['ProbeName'],*[r.get(k,'') for k in('gProcessedSignal','rProcessedSignal','gIsWellAboveBG','rIsWellAboveBG','gIsPosAndSignif','rIsPosAndSignif','gBGSubSignal','rBGSubSignal')]))
  return out
if __name__=='__main__':
  t=tarfile.open(tar)
  def it():
    for m in t: 
      if m.isfile(): yield m.name,t.extractfile(m).read()
  import multiprocessing as mp
  with mp.Pool(3) as p,open(f'{g}_fe.tsv','w') as o:
    o.write('gsm\tprobe\tgSig\trSig\tgWell\trWell\tgPos\trPos\tgBG\trBG\n')
    for r in p.imap(one,it()):
      for x in r:o.write('\t'.join(x)+'\n')
