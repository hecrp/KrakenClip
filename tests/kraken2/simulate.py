import random
random.seed(17)
B="ACGT"
def rnd(n): return "".join(random.choice(B) for _ in range(n))
def mutate(s, rate):
    return "".join(random.choice(B) if random.random()<rate else c for c in s)
shared_entero = rnd(3000)      # Enterobacteriaceae core
shared_staph = rnd(2000)
genomes = {
 562:   shared_entero + rnd(6000),
 83333: None,
 28901: shared_entero + rnd(6000),
 1280:  shared_staph + rnd(6000),
 2242:  rnd(6000),
 9606:  rnd(8000),
 10710: rnd(5000),
}
genomes[83333] = genomes[562][:5000] + rnd(3000)   # K-12 shares half of E. coli
with open("library.fa","w") as f:
    for t,s in genomes.items():
        f.write(f">seq{t}|kraken:taxid|{t}\n{s}\n")
reads1=open("reads_1.fq","w"); reads2=open("reads_2.fq","w"); single=open("reads.fq","w")
def frag(t, n=150):
    g=genomes[t]; i=random.randrange(len(g)-n); return g[i:i+n]
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
taxa=list(genomes)
for i in range(600):
    kind=random.random()
    if kind<0.45:
        s=mutate(frag(random.choice(taxa)), random.choice([0,0.01,0.03,0.06]))
    elif kind<0.75:   # chimera of two or three taxa
        k=random.choice([2,3]); parts=[frag(random.choice(taxa), 150//k+1) for _ in range(k)]
        s=mutate("".join(parts)[:150], random.choice([0,0.02]))
    elif kind<0.85:
        s=rnd(150)
    else:
        s=frag(random.choice(taxa)); p=random.randrange(100); s=s[:p]+"N"*random.randint(1,30)+s[p+30:]; s=s[:150]
    m=rc(mutate(frag(random.choice(taxa)) if random.random()<0.3 else s, 0.01))
    q="I"*len(s)
    single.write(f"@r{i}\n{s}\n+\n{q}\n")
    reads1.write(f"@r{i}/1\n{s}\n+\n{q}\n"); reads2.write(f"@r{i}/2\n{m}\n+\n{'I'*len(m)}\n")
