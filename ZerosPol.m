function Bounds = ZerosPol(e,r,Nblocks)
mineig = 100;
maxeigneg = -100;
mineigpos = 100;
maxeig = 0;

coeff0 = 1;
coeff1 = [1 -e(1)];
%%  U_k+1(x) =  (x (1 + r_k)  + (-1)^k+1 e_k) U_k(x) -  r_k(x + (-1)^k)^2 U_k-1(x) 
%%  U_k+1(x) =  (x + (-1)^k+1 e_k) U_k(x) -  r_k U_k-1(x) 

for j = 0:Nblocks-1
	if j == 0
	coeffk = coeff1;
	radici = roots(coeffk);
	else
        v0 = [(1+r(j))*coeff1 0];
        v1 = (-1)^(j+1)*e(j+1) *[0 coeff1] ;
        v2 = [coeff0 0 0] ;
        v3 = 2*(-1)^j*[0 coeff0 0] ;
        v4 = [0 0 coeff0];
        coeffk = v0 +v1 - r(j)*(v2 + v3 + v4);

%coeffk = [coeff1 0] + (-1)^(j+1)*e(j+1) *[0 coeff1] - r(j)*[0 0 coeff0];
	coeff0 = coeff1;
	coeff1 = coeffk;
	radici = roots(coeffk);
	end
       	z = real(radici);
	z = sort(z);

	if j == 0
Bounds = [-100 -100 z(1) z(1)];
	end
	if j  > 0
	zmin = min(z);
	if zmin < mineig
		mineig = zmin;
		g1 = [e r];
	end
	q = find(z < 0);
	zmaxneg = max(z(q));
	if zmaxneg > maxeigneg
		maxeigneg = zmaxneg;
		g2 = [e r];
	end
	q = find(z > 0);
	zminpos = min(z(q));
	if zminpos < mineigpos
		mineigpos = zminpos;
		g3 = [e r];
	end

	zmax = max(z);
	if zmax > maxeig
		maxeig = zmax;
		g4 = [e r];
	end
	end
        if  j > 0
Bounds = [mineig max(maxeigneg,Bounds(2)) min(mineigpos,Bounds(3))  maxeig];
	end
	end
