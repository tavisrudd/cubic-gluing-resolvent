/* Writes degenerations-certificate.json.  Not part of "make check", which only
   checks the certificate.  Run in this directory:

     nix shell nixpkgs#pari -c gp -q degenerations-certificate.gp > out.json

   It solves  m(s) x_1^6 = sum_j H_j dF_s/dx_j  for forms H_j of degree four
   over Q(s).  The equation is graded by the weight sum i e_i modulo five, so
   there are 42 equations and 70 unknown coefficients.  The list "omitted" sets
   28 of them to zero.  It was found by a search for a solution whose
   denominator has no zeros besides 0, 3, -3 and the roots of 3s^2+5. */
mon = [[3,0,0,0,0],[1,1,0,0,1],[1,0,1,1,0],[0,2,0,1,0],[0,1,2,0,0],[0,0,1,0,2],[0,0,0,2,1]];
coe = [-24, 6*(1-s), 6*(1+s), 3+s, 3-s, 3+s, 3-s];
forms(d) = {my(L=List()); for(a=0,d, for(b=0,d-a, for(c=0,d-a-b, for(e=0,d-a-b-c,
  listput(L,[a,b,c,e,d-a-b-c-e]))))); Vec(L)};
weight(e) = (e[2]+2*e[3]+3*e[4]+4*e[5])%5;
rows = select(e->weight(e)==1, forms(6));
cols = List();
for(j=0,4, foreach(select(e->weight(e)==(1+j)%5, forms(4)), h, listput(cols,[j,h])));
omitted = [6,7,10,11,15,18,19,22,25,26,30,34,37,40,42,43,44,45,47,53,54,55,59,63,64,68,69,70];
keep = select(n->!setsearch(Set(omitted),n), [1..#cols]);
column(c) = {my(v=vectorv(#rows), j=c[1]+1, e); for(m=1,#mon, if(mon[m][j],
  e=mon[m]; e[j]--; e+=c[2]; v[select(r->r==e,rows,1)[1]] += mon[m][j]*coe[m])); v};
M = matconcat(vector(#keep, n, column(cols[keep[n]])));
S = matsolve(M, vectorv(#rows, i, rows[i]==[0,6,0,0,0]));
D = denominator(S); T = S*D; g = content(T); T /= g; D /= g;
base = s*(s-3)^2*(s+3)^5*(3*s^2+5);
q = D/base;
if(poldegree(q)!=0 || denominator(content(T))!=1 || denominator(q)!=1, error("unexpected denominator"));
print("{\"constant\": ", q, ",");
print(" \"cofactors\": [");
used = select(n->T[n]!=0, [1..#keep]);
{for(k=1,#used, c=cols[keep[used[k]]];
  print("  [", c[1], ", ", c[2], ", ", Vecrev(T[used[k]]), "]", if(k<#used, ",", "")))};
print("]}");
quit;
