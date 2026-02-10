function bad = interlace(b,l)

	bad = 0;
	if b(1) > l(1)
		bad = 1;
	end
	if b(2) < l(2)
		bad = 10+bad;
	end
	if b(3) > l(3)
		bad = 100+bad;
	end
	if b(4) < l(4)
		bad = 1000+bad;
	end
