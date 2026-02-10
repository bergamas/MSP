function Bounds = FindBounds_5(alphaE,betaE,alphaR,betaR,Nblocks)

AllComb = zeros(4,2*Nblocks-1);

ind = 0;
for i1 = 0:1
for i2 = 0:1
for i3 = 0:1
for i4 = 0:1
	v = [i1 i2 i3 i4];
	ind = ind+1;
	AllComb(ind,:) = [alphaE betaR.*v + alphaR.*(ones(1,Nblocks-1)-v)];
	ind = ind+1;
	AllComb(ind,:) = [betaE betaR.*v + alphaR.*(ones(1,Nblocks-1)-v)];
end
end
end
end

nComb = size(AllComb,1);;
Bounds = [100 -100 100 0];
for j = 1:nComb
	coeff = AllComb(j,:);
	bounds_target = ZerosPol(coeff(1:Nblocks),coeff(Nblocks+1:end),Nblocks);
	if bounds_target(1) < Bounds(1)
		Bounds(1) = bounds_target(1);
	end
	if bounds_target(2) > Bounds(2)
		Bounds(2) = bounds_target(2);
	end
	if bounds_target(3) < Bounds(3)
		Bounds(3) = bounds_target(3);
	end
	if bounds_target(4) > Bounds(4)
		Bounds(4) = bounds_target(4);
	end
end

Bounds = sort(Bounds);
