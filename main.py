# Fastest Python factorer for integers below 2^62: one gcd against the
# primorial of primes <= 2000 strips every small factor, deterministic
# Miller-Rabin (Sinclair bases; 2,7,61 below 2^32) proves primality,
# perfect square/cube checks split prime powers, and Pollard-Brent rho
# with batched gcd (unrolled, product reduced every 3 steps) splits the rest.
import os
from math import gcd,isqrt
P=int("60c38376397599395ea32af36cd6de39fee5b5a27f46514d5c4f5f08562b66e8fdf5c2299b5bb6d7e5b82a2f01f3a76880d66bc450832f1020f8604a7416dbee83e5bee248d5c6009114a7e78384e809118a1af9bd82012fc44e0a39f326d66c2516e0f6b8927028db6417f37a34fd9dd7541ee3e6bc147b92d9b50eb882de04f48c83259c8cdaaf6652b604c472ec8869a00f91e448773f822375b703790a8d389885fddd840a6397a003b4ba0aac3d3b94e73cf4d2f2b23e0f30dd22af600a58e2f7406e2b63ef94cdb4f3a7ea312d073ea21accaf53545a71f3694984d2fd8fc5e6e58e51fa57e142f0a56e8c2e0f5998ae44d5f8cc4f958330bc6e3541549198a13f7234b0b73956e42283eeee4037b74c28713c5e11603d027e52046b80a9dac46564accbba7b36ef006002bc4c5527a994fba2b0d5e17f62ad9149b50e0cd7e96058f19c2fc377d1ac6fece3bf1a2ea3e8b244b728edc5255c866e",16)
SP=[2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997, 1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087, 1091, 1093, 1097, 1103, 1109, 1117, 1123, 1129, 1151, 1153, 1163, 1171, 1181, 1187, 1193, 1201, 1213, 1217, 1223, 1229, 1231, 1237, 1249, 1259, 1277, 1279, 1283, 1289, 1291, 1297, 1301, 1303, 1307, 1319, 1321, 1327, 1361, 1367, 1373, 1381, 1399, 1409, 1423, 1427, 1429, 1433, 1439, 1447, 1451, 1453, 1459, 1471, 1481, 1483, 1487, 1489, 1493, 1499, 1511, 1523, 1531, 1543, 1549, 1553, 1559, 1567, 1571, 1579, 1583, 1597, 1601, 1607, 1609, 1613, 1619, 1621, 1627, 1637, 1657, 1663, 1667, 1669, 1693, 1697, 1699, 1709, 1721, 1723, 1733, 1741, 1747, 1753, 1759, 1777, 1783, 1787, 1789, 1801, 1811, 1823, 1831, 1847, 1861, 1867, 1871, 1873, 1877, 1879, 1889, 1901, 1907, 1913, 1931, 1933, 1949, 1951, 1973, 1979, 1987, 1993, 1997, 1999]
def prime(m):
    d=m-1;s=(d&-d).bit_length()-1;d>>=s
    for a in (2,7,61) if m<4294967296 else (2,325,9375,28178,450775,9780504,1795265022):
        if a>=m:a%=m
        if not a:continue
        x=pow(a,d,m)
        if x==1 or x==m-1:continue
        for _ in range(s-1):
            x=x*x%m
            if x==m-1:break
        else:return False
    return True
def rho(n):
    c=1;y=2
    while True:
        g=r=q=1
        while g==1:
            x=y
            if r>=64:
                for _ in range(r>>6):
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
                    y=(y*y+c)%n
            else:
                for _ in range(r):y=(y*y+c)%n
            k=0
            while k<r and g==1:
                ys=y
                if r-k>=96:
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    k+=96
                elif r-k>=32:
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;y=(y*y+c)%n;q*=x-y;q%=n
                    k+=32
                else:
                    for _ in range(r-k):
                        y=(y*y+c)%n;q=q*(x-y)%n
                    k=r
                g=gcd(q,n)
            r<<=1
        if g==n:
            g=1
            while g==1:
                ys=(ys*ys+c)%n
                g=gcd(x-ys,n)
            if g==n:
                c+=1;y=2+c;continue
        return g
def factor(m,out):
    stack=[m]
    while stack:
        m=stack.pop()
        if m==1:continue
        g=gcd(m,P)
        if g>1:
            for p in SP:
                if p*p>g:break
                if g%p==0:
                    while m%p==0:out.append(p);m//=p
                    g//=p
                    if g==1:break
            if g>1:
                while m%g==0:out.append(g);m//=g
            if m==1:continue
        if m<4000000:out.append(m);continue
        if prime(m):out.append(m);continue
        r=isqrt(m)
        if r*r==m:stack.append(r);stack.append(r);continue
        if m>8000000000:
            r=round(m**(1/3))
            while (r+1)**3<=m:r+=1
            while r**3>m:r-=1
            if r**3==m:stack.extend((r,r,r));continue
        d=rho(m);stack.append(d);stack.append(m//d)
def main():
    I=os.environ.get("MAKEFUN_INPUT_DIR","/input")
    O=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    f=os.listdir(I)[0]
    data=open(I+"/"+f,"rb").read().split()
    n=int(data[0]);cache={};lines=[]
    for tok in data[1:n+1]:
        x=int(tok);s=cache.get(x)
        if s is None:
            out=[];factor(x,out);out.sort();s=" ".join(map(str,out));cache[x]=s
        lines.append(s)
    o=f[:-3]+".out" if f.endswith(".in") else f+".out"
    open(O+"/"+o,"w").write("\n".join(lines)+"\n")
main()
