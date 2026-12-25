Three finite computational claims about consecutive primes p_1=2<p_2<..., d_n = p_{n+1}-p_n, all up to 10^13.
Data and code (READ-ONLY, do not modify): /root/w/gap13/ (pg.cpp + combine.py -> combine_1e13.txt and combine_1e13_xex1e12.txt;
pg218.cpp + combine218.py -> combine218_1e13.txt; chunk outputs cdir/c*.txt and tdir/t*.txt, chunk k covers [k*10^9,(k+1)*10^9);
verify_blocks_1e13.txt; inf_1e12_1e13.txt). These programs were already used (and independently verified) for the same claims to 10^12.

#218: for x = 10^13, counting indices n with p_n <= x: G=#{d_{n+1}>d_n}=169,797,802,340, E=#{d_{n+1}=d_n}=6,470,105,925,
L=#{d_{n+1}<d_n}=169,797,628,574, G+E+L = pi(10^13) = 346,065,536,839. Largest tie d_n=d_{n+1}=300 at p_n=6,537,587,646,371
(no larger tie with p_n <= 10^13). Most frequent tie sizes listed in combine218_1e13.txt.

#233: C_N = sum_{n<=N} d_n^2. For every 100 <= N <= 346,065,536,838 (all gaps with both ends below 10^13):
C_N <= 2.15533 N (log N)^2 (the max of the ratio is 2.1553216 at N=631,756,194, already verified; on x in (10^12,10^13] the rigorous
sub-block upper bound is 2.1530213). C(10^13) (gaps with right end < 10^13) = 525,385,472,179,865. Largest gap below 10^13 = 674.
Tail: #{d_n >= 600} = 15, #{d_n>=500} = 892, #{d_n>=400} = 52,636 (n <= N_max).

#238: R_D(X) = max{ b-a+1 : p_b <= X, p_{i+1}-p_i > D for all a<=i<b }. At X = 10^13:
D: 2:476 4:256 6:123 8:109 10:80 12:58 14:51 16:49 18:39 20:36 30:24 40:18 50:15 60:11 80:9 100:8, with maximizing blocks
in combine_1e13.txt (RD lines: start prime) and verify_blocks_1e13.txt.
