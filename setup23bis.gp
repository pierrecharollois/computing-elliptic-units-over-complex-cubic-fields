\\ ---------------------------------------------------------------------------
\\ setup23cbis.gp
\\
\\ Section 5.4 of BCG (arXiv:2311.04110).  K = Q(beta), where
\\ beta^3 - beta + 1 = 0, is the complex cubic field of smallest
\\ discriminant, -23.  It has class number 1, and -beta is a fundamental
\\ unit.  We take f = (5), and for the smoothing ideal a the prime of
\\ norm 7.  The narrow ray class group mod f is cyclic of order 4, generated
\\ by the class of the inert prime b = (2), and beta^24 generates O^{+,x}_f.
\\ The complex embedding is the one with Im(beta) > 0.
\\
\\ We compute u_a(f) = Gamma_{a,h}(f) of Definition 2.4, as a product of
\\ values of the elliptic Gamma function (formula (2.7)), and recognize it
\\ with algdep.  Its minimal polynomial over K is the quartic of section 5.4,
\\   x^4 + (70beta^2+15beta-104) x^3 - (65beta^2+155beta+89) x^2
\\       + (70beta^2+15beta-104) x + 1.
\\
\\ Needs Baby_step_GammaFelder33.gp in the same directory.
\\ ---------------------------------------------------------------------------

\\ Changing parisizemax inside a read() stops the reading of the file: to
\\ read this file from a gp session, set parisizemax to 2*10^9 beforehand.
if(default(parisizemax) < 2*10^9, default(parisizemax, 2*10^9));

TARGETDIGITS = 1000;                  \\ number of digits wanted
PREC   = TARGETDIGITS + 20;          \\ working precision
BDTERM = TARGETDIGITS + 10;          \\ the Lambert series are cut at 10^-BDTERM
BBD    = 8*BDTERM;                   \\ maximal number of terms
default(realprecision, PREC);

read("Baby_step_GammaFelder33.gp");

K23    = bnfinit(y^3 - y + 1);
p7     = idealprimedec(K23, 7)[1];   \\ the prime of norm 7
EPSPOW = 24;                         \\ beta^24 generates O^{+,x}_f
BETAC  = polroots(y^3 - y + 1)[3];   \\ the complex root with Im > 0

\\ ---------------------------------------------------------------------------
\\ Lattice routines.
\\   outil3gcd(x,u0,v0)   [x1,y1] with 0 <= x + u0*x1 + v0*y1 < gcd(u0,v0)
\\   COSET(B1,b)          for each d1 = 0..B1-1 a vector [d1,d2,d3] with
\\                        0 <= b[1]*d1 + b[2]*d2 + b[3]*d3 < gcd(b[2],b[3])
\\   Hermitesmallsur2(M)  Hermite form: [UU,HH] with UU*M = HH upper
\\                        triangular (up to signs), small entries above
\\                        the diagonal
\\   gpouraabb(aa,bb)     UU in SL_3(Z) with UU*aa = [1,0,0] and
\\                        UU*bb = [u,v,0], v > 0; returns [UU, v]
\\   findera(gam,u)       the primitive form vanishing on gam and gam*u

outil3gcd(x,u0,v0)={
local(D,x1,y1,xx,yy, attempt);
[xx, yy,D]=gcdext(u0,v0);
q=floor(x/D);
x1=-q*xx;
y1=-q*yy;
attempt=x+(u0*x1+v0*y1);
if(attempt<0, print("attention"));
if(attempt>D-1, print("attention"));
return([x1,y1])
}

COSET(B1, b)={
local(d1,d2,d3, LIST);
LIST=listcreate();
for(d1=0, B1-1,
  [d2, d3]=outil3gcd(d1*b[1],b[2],b[3]);
  listput(LIST, [d1,d2,d3]));
return(LIST)
}

Hermitesmallsur2(M)={
local(test, try,q,r, MM, INVOL, H, V, U,UU,  HH, transv1, transv2,transv3);
MM=matdet(M)*M^(-1);
test=mathnf(MM, 1);
H=test[1];
V=test[2];
if(matdet(V)==-1, V=-V);
HH=H^(-1)*matdet(M);
UU=V^(-1);
u=HH[1, 2]; v=HH[2, 2];
s=HH[2, 3]; t=HH[3, 3];
if(abs(u)>abs(v)/2 , q=round(u/v); transv1=[1,-q,0;0,1,0; 0,0,1]; UU=transv1*UU;
  HH=transv1*HH);
r=HH[1, 3];
if(abs(s)>abs(t)/2 , q=round(s/t); transv2=[1,0,0;0,1,-q; 0,0,1]; UU=transv2*UU;
  HH=transv2*HH);
if(abs(r)>abs(t)/2 , q=round(r/t); transv3=[1,0,-q;0,1,0; 0,0,1]; UU=transv3*UU;
  HH=transv3*HH);
if(HH[1, 1]<0, UU=[-1,0,0;0,-1,0; 0,0,1]*UU; HH=[-1,0,0;0,-1,0; 0,0,-1]*HH);
if(HH[2, 2]<0, UU=[1,0,0; 0,-1,0; 0,0,-1]*UU; HH=[1,0,0;0,-1,0; 0,0,-1]*HH);
return([UU, HH])
}

gpouraabb(aa,bb)={
local(UU,HH,  MM);
MM=[aa[1], bb[1], prime(7); aa[2], bb[2], prime(3); aa[3], bb[3], prime(5)];
[UU, HH]=Hermitesmallsur2(MM);
if(HH[1,1]==1, , print("attention", HH[1,1]));
return([UU, HH[2, 2]])
}

findera(gam,u)={
local(M);
M=matrix(2, 3);
M[1, ]=gam;
M[2, ]=gam*u;
return(matkerint(M,)~)
}

\\ ---------------------------------------------------------------------------
\\ getbasis(FF, SMOOTH, RAM, IDEALB, EPSPOW): the data depending only on the
\\ class, for f = RAM, a = SMOOTH, b = IDEALB and L = f b^-1.
\\ (om1,om2,om3) is a basis of L, in the real embedding, such that
\\ a^-1 L = L + Z om3/N(a), and q*1 = MM[1]*om1 + MM[2]*om2 + MM[3]*om3 with
\\ q = MM[4] the smallest positive integer in f.  MAT2 is the matrix of
\\ eps^EPSPOW on this basis, eps being the fundamental unit with 0 < eps < 1,
\\ and its eigenvector for the eigenvalue sigma_C(eps^EPSPOW), where
\\ sigma_C(beta) = BETAC, gives up to a factor the values of sigma_C on om1,
\\ om2, om3.  ORI = 1 or -1 is the orientation of (om1,om2,om3) with respect
\\ to (sigma_R, sigma_C).
\\ Returns [om1,om2,om3, MAT2, MM, N(a), q, real root, eigenvector, ORI].

getbasis(FF, SMOOTH, RAM, IDEALB, EPSPOW)={
local(rooot,N,Qq,LL,AABB,AALL,HN0,HN2,MATMAT,uu,vv,dd,eps,eps1,Eps,
      L1,L2,L3,MAT2,MM,ommm1,ommm2,ommm3,omm1,omm2,omm3,om1,om2,om3,
      mu1,mu2,mu3,Lk1,Lk2,Lk3,LAM,VEC,ev,jc,X,ORI);
rooot = polroots(FF.pol)[1];  \\ the real root
N = idealnorm(FF, SMOOTH);
Qq = idealdown(FF, RAM);
LL = idealdiv(FF, RAM, IDEALB,);  \\ L = f b^-1
AABB = idealmul(FF, SMOOTH, IDEALB);
AALL = idealdiv(FF, RAM, AABB,);  \\ a^-1 L
HN0 = idealhnf(FF, AALL);
[ommm1,ommm2,ommm3] = subst(FF.zk*HN0, y, rooot);
[omm1,omm2,omm3] = [ommm1/Qq, ommm2, ommm3];
HN2 = idealhnf(FF, LL);
[mu1,mu2,mu3] = subst(FF.zk*HN2, y, rooot);
\\ L inside the lattice of the omm, and a basis of L adapted to it
Lk1 = lindep([omm1,omm2,omm3, mu1]);
Lk2 = lindep([omm1,omm2,omm3, mu2]);
Lk3 = lindep([omm1,omm2,omm3, mu3]);
MATMAT = -[Lk1[1],Lk1[2],Lk1[3]; Lk2[1],Lk2[2],Lk2[3]; Lk3[1],Lk3[2],Lk3[3]];
[uu,vv,dd] = matsnf(MATMAT, 1);
if(dd[1,1] != N*Qq, print("attention: SNF ", [dd[1,1],dd[2,2],dd[3,3]]));
[om3,om2,om1] = [omm1,omm2,omm3]*mattranspose(vv^(-1))*[N*Qq,0,0; 0,1,0; 0,0,1];
\\ the unit
eps1 = lift(FF.fu)[1];
eps = real(subst(lift(FF.fu), y, rooot)[1]);
if(eps<0, eps=-eps; eps1=-eps1);
if(eps>1, eps=1/eps; eps1=lift(Mod(1/eps1,FF.pol)));
if(idealnorm(FF, idealadd(FF, Mod(eps1,FF.pol)^EPSPOW - 1, RAM)) != idealnorm(FF, RAM),
  print("attention: eps^", EPSPOW, " is not 1 mod f"));
Eps = eps^EPSPOW;
L1 = lindep([om1,om2,om3, Eps*om1]);
L2 = lindep([om1,om2,om3, Eps*om2]);
L3 = lindep([om1,om2,om3, Eps*om3]);
MAT2 = [L1[1],L1[2],L1[3]; L2[1],L2[2],L2[3]; L3[1],L3[2],L3[3]];
if(matdet(MAT2)<0, MAT2 = -MAT2);
if(matdet(MAT2)!=1, print("attention: det(MAT2) = ", matdet(MAT2)));
MM = lindep([om1,om2,om3, -1]);
MM = sign(MM[4])*MM;
[LAM,VEC] = mateigen(MAT2, 1);
ev = subst(lift(Mod(eps1, FF.pol)^EPSPOW), y, BETAC);  \\ sigma_C(eps^EPSPOW)
jc = 1; for(j=2, 3, if(abs(LAM[j]-ev) < abs(LAM[jc]-ev), jc = j));
X = VEC[,jc];
ORI = sign(real(matdet([om1, om2, om3;
  real(X[1]), real(X[2]), real(X[3]);
  imag(X[1]), imag(X[2]), imag(X[3])])));
return([om1,om2,om3, MAT2, MM, N, Qq, rooot, X, ORI])
}

\\ ---------------------------------------------------------------------------
\\ getwedge(BAS, jjj,kkk,lll): the admissible element of L is
\\   lambda = N*q*jjj*om1 + N*q*kkk*om2 + (MM[3] + q*lll)*om3,
\\ with N = N(a), and gam is the vector of its three coordinates.  Then
\\ lambda = q mod qL, and lambda/N generates a^-1 L / L when MM[3] + q*lll
\\ is prime to N.  gam is taken primitive, hence lambda = gamma or -gamma.
\\ findera gives the form b vanishing on lambda and eps*lambda, and MAT2*b is
\\ eps^-1 b; gpouraabb brings the pair to ([1,0,0], [u,v,0]) with v = s, and
\\ there alpha, beta, gamma of (2.5) are explicit.  rho = 1 or -1 according
\\ as gamma = lambda or -lambda, so that the points of (2.7) are
\\   z = (delta(x) + h(x))/gamma(x),  with h = lambda/q = rho*gamma/q
\\ and delta in F/Z gamma (given by COSET); each z is shifted by I*10^(5-PREC).
\\ Returns [tau, sigma, list of the z, N(a), s, gam].

getwedge(BAS, jjj,kkk,lll)={
local(MAT2,MM,N,Qq,gam,aa,bb,UU,ss,bbb,newb,uu,vv,tt,kk,ll,dd,
      beta,alpha,GAMMA,cc,rho,FACTOR,xx,TAU,SIGMA,LISTEF,ZL,d1,d2,d3,zz,h,PERT);
MAT2=BAS[4]; MM=BAS[5]; N=BAS[6]; Qq=BAS[7];
gam = [N*Qq*jjj, N*Qq*kkk, MM[3] + Qq*lll];
if(content(gam) != 1, error("gam = ", gam, " is not primitive"));
if(gcd(gam[3], N) != 1, error("gam = ", gam, ": lambda is not admissible"));
aa = findera(gam, MAT2);
bb = (MAT2*aa~)~;
[UU, ss] = gpouraabb([aa[1,1],aa[1,2],aa[1,3]], [bb[1,1],bb[1,2],bb[1,3]]);
bbb = [bb[1,1],bb[1,2],bb[1,3]];
newb = UU*(bbb~);
[uu,vv,tt] = newb~;
LISTEF = COSET(ss, newb~);
[kk,ll,dd] = gcdext(vv,tt);
if(dd != ss, error("gcd(v,t) = ", dd, " but s = ", ss));
beta = [0, kk, ll];
alpha = [ss,0,0] - uu*beta;
GAMMA = [0, -tt/ss, vv/ss];
\\ gamma back in the coordinates of gam
cc = GAMMA*UU;
rho = 0; for(j=1, 3, if(gam[j] != 0 && rho == 0, rho = sign(cc[j]/gam[j])));
FACTOR = -rho;
xx = (UU*BAS[9])~;
TAU = (alpha*xx~)/(GAMMA*xx~);
SIGMA = (beta*xx~)/(GAMMA*xx~);
PERT = 1.*10^(5-PREC);
ZL = listcreate();
for(h=1, length(LISTEF),
  [d1,d2,d3] = LISTEF[h];
  zz = (([d1,d2,d3] - GAMMA*FACTOR/Qq)*xx~)/(GAMMA*xx~);
  listput(ZL, zz + I*PERT));
return([TAU, SIGMA, ZL, N, ss, gam])
}

\\ ---------------------------------------------------------------------------
\\ classinvariant(BAS, jjj,kkk,lll): with N = N(a) and the points z of getwedge,
\\   PROD    = prod Gamma(z, tau, sigma)        = Gamma_{b,eps^-1 b}(h(x),x; L),
\\   PRODBIS = prod Gamma(N*z, N*tau, N*sigma)  = Gamma_{b,eps^-1 b}(h(x),x; a^-1 L)
\\ (the second by Lemma 2.3 and the distribution relation of Gamma), so that
\\ PROD^N / PRODBIS is Gamma_{a,h}(L), see the formula after (2.13), when the
\\ basis om is positively oriented.   Returns [Gamma_{a,h}(L), s, gam].

classinvariant(BAS, jjj,kkk,lll)={
local(W,TAU,SIG,ZL,NA,ss,PROD,PRODBIS,z1,z2,i,TOT);
W = getwedge(BAS, jjj,kkk,lll);
TAU=W[1]; SIG=W[2]; ZL=W[3]; NA=W[4]; ss=W[5];
PROD=1.; PRODBIS=1.;
for(i=1, length(ZL),
  z1 = ZL[i]; z1 = z1 - round(real(z1));
  z2 = NA*ZL[i]; z2 = z2 - round(real(z2));
  PROD = PROD*lessnaifGamma(z1, TAU, SIG, BBD, BDTERM);
  PRODBIS = PRODBIS*lessnaifGamma(z2, NA*TAU, NA*SIG, BBD, BDTERM));
TOT = (PROD^NA/PRODBIS)^BAS[10];
return([TOT, ss, W[6]])
}

\\ ---------------------------------------------------------------------------
\\ The invariant u_a(f) = Gamma_{a,h}(f); the arguments 2, 1, 1 give lambda.

uf = classinvariant(getbasis(K23, p7, 5, 1, EPSPOW), 2, 1, 1)[1];
print("u_a(f) = ", uf);

\\ The minimal polynomial of uf over Q, and its factor over K vanishing at uf.

PABS = algdep(uf, 12);
print("over Q: ", PABS);
print("evaluation at uf ", subst(PABS,x,uf));
FAC = nffactor(K23, PABS)[,1];
for(i=1, #FAC, if(abs(subst(subst(lift(FAC[i]), y, BETAC), x, uf)) < 1e-50, print("over K: ", lift(FAC[i]))));
