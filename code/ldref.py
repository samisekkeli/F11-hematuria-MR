import pysam,sys,numpy as np,pickle
chrom,start,end,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
G="https://ftp.ebi.ac.uk/1000g/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
f=pysam.VariantFile(G+f"1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
eur=[l.split()[1] for l in open('ped.txt') if l.split()[-1]=='EUR' and l.split()[2]=='0' and l.split()[3]=='0']
eur=[s for s in eur if s in f.header.samples]
f.subset_samples(eur)
ids=[];G_=[]
for r in f.fetch(f"chr{chrom}",start,end):
    if len(r.alts)!=1 or len(r.ref)!=1 or len(r.alts[0])!=1: continue
    g=np.array([sum(x['GT']) for x in r.samples.values()],dtype=np.int8)
    af=g.mean()/2
    if af<0.005 or af>0.995: continue
    ids.append((r.pos,r.ref,r.alts[0],af)); G_.append(g)
pickle.dump((ids,np.array(G_)),open(out,'wb'))
print(out,len(ids),len(eur))
