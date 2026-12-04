// Unit test for EmpiricalPval.h: g++ -std=c++11 -Iinclude test/test_empirical_pval.cpp -o /tmp/t && /tmp/t
#include "EmpiricalPval.h"
#include <cstdio>
#include <cassert>
int main(){
    std::map<int, std::map<int, long> > hist; std::map<int, std::vector<long> > tail;
    // bin 5 (5 kb, unsmoothed): counts 1 x 90, 2 x 8, 10 x 2  -> 100 entries
    hist[5][1] = 90; hist[5][2] = 8; hist[5][10] = 2;
    // bins 100..102 (beyond 25 kb, pooled over +-50 bins): 50 entries of 1 each and one entry of 4 in bin 101
    hist[100][1] = 50; hist[101][1] = 50; hist[101][4] = 1; hist[102][1] = 50;
    EmpNC::BuildTails(hist, tail, 1000, 101);
    double p;
    p = EmpNC::Pval(tail, 5, 1);  printf("bin5 c1 %.4f (expect 1.0000)\n", p);  assert(std::fabs(p - 1.0) < 1e-12);
    p = EmpNC::Pval(tail, 5, 2);  printf("bin5 c2 %.4f (expect %.4f)\n", p, 11.0/101); assert(std::fabs(p - 11.0/101) < 1e-12);
    p = EmpNC::Pval(tail, 5, 11); printf("bin5 c11 %.4f (expect %.4f)\n", p, 1.0/101); assert(std::fabs(p - 1.0/101) < 1e-12);
    p = EmpNC::Pval(tail, 7, 2);  printf("bin7 -> nearest lower bin5: %.4f\n", p); assert(std::fabs(p - 11.0/101) < 1e-12);
    p = EmpNC::Pval(tail, 3, 2);  printf("bin3 (no lower bin) %.1f (expect 1)\n", p); assert(p == 1.0);
    p = EmpNC::Pval(tail, 100, 4); printf("bin100 pooled c4 %.5f (expect %.5f)\n", p, 2.0/152); assert(std::fabs(p - 2.0/152) < 1e-12);
    p = EmpNC::Pval(tail, 102, 2000); printf("bin102 c>CMAX %.5f (expect %.5f)\n", p, 1.0/152); assert(std::fabs(p - 1.0/152) < 1e-12);
    printf("all tests passed\n"); return 0;
}
