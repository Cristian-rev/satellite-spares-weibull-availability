import sys; sys.path.insert(0, sys.argv[1])
from sim_core import *
cases = [(5,10),(7,20),(10,20)]; tr, p = 0.25, 0.9
chap = {(5,10):(3.9,.393,.28,.972,.56,.9985),(7,20):(5.9,.295,.19,.986,.38,.9996),(10,20):(7.9,.395,.14,.986,.28,.9996)}
print(f"{'U':>3}{'T':>4} | {'src':<10}{'tau':>6}{'Pa':>7}{'n/L0':>7}{'A0':>9}{'n/L1':>7}{'A1':>10}")
for U,T in cases:
    c = chap[(U,T)]; print(f"{U:>3}{T:>4} | {'Cap.6':<10}{c[0]:>6}{c[1]:>7}{c[2]:>7}{c[3]:>9}{c[4]:>7}{c[5]:>10}")
    t0,pa,n0,a0 = maral(U,T,tr,p,0); _,_,n1,a1 = maral(U,T,tr,p,1)
    print(f"{'':>8}| {'Ec.corr.':<10}{t0:>6.2f}{pa:>7.3f}{n0:>7.3f}{a0:>9.4f}{n1:>7.3f}{a1:>10.5f}")
    life = lambda r,n,T=T: life_exp(r,n,T)
    (A0,e0),(N0,f0) = simulate(U,tr,p,life,0); (A1,e1),(N1,f1) = simulate(U,tr,p,life,1)
    ae,ne = renewal_exact_exp(U,T,tr,p); print(f"{"":>8}| {"Exacta":<10}{"":>6}{"":>7}{ne:>7.3f}{ae:>9.4f}")
    print(f"{'':>8}| {'MonteCarlo':<10}{'':>6}{'':>7}{N0:>7.3f}{A0:>9.4f}{N1:>7.3f}{A1:>10.5f}")
    print(f"{'':>8}| {'  IC95 ±':<10}{'':>6}{'':>7}{f0:>7.3f}{e0:>9.4f}{f1:>7.3f}{e1:>10.5f}")
