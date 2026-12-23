import pysam,sys
url,region,out=sys.argv[1:4]
t=pysam.TabixFile(url)
with open(out,'w') as f:
    f.write(t.header[-1] if t.header else '' ); f.write('\n') if t.header else None
    n=0
    for r in t.fetch(region=region.replace('chr','')):
        f.write(r+'\n'); n+=1
print(out,n)
