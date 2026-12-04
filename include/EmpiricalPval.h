//
//  EmpiricalPval.h
//  HiCapTools
//
//  Empirical negative-control p-values (PValueMethod = EmpiricalNC).
//  For each distance bin the non-zero negative-control (NC) junction counts are pooled over the same
//  window that is used to smooth the mean / SD background (bins < 25 kb: the bin itself; beyond: +- WindowSize/2 bins).
//  p(count c, bin b) = (#pooled NC entries with count >= c + 1) / (#pooled NC entries + 1)
//  i.e. the share of NC contacts at that distance that reach at least this count (add-one, never 0).
//  This replaces the normal approximation 1 - Phi((c - mean) / SD), which is anti-conservative for skewed count data.
//

#ifndef HCT_PROXDET_INC_EMPP_H_
#define HCT_PROXDET_INC_EMPP_H_

#include <map>
#include <vector>
#include <cmath>
#include <algorithm>

namespace EmpNC {

const int CMAX = 1000; // counts above CMAX are pooled into one bucket (conservative for c > CMAX)

// Build the tail table: tail[bin][c] = number of pooled NC entries with count >= c (c = 0 .. CMAX+1)
inline void BuildTails(const std::map<int, std::map<int, long> >& hist, std::map<int, std::vector<long> >& tail, int binsize, int windowSize){
    tail.clear();
    if(hist.empty()) return;
    int first25kb = (int) std::ceil(25000 / (double) binsize);
    int half = windowSize / 2;
    for(auto hb = hist.begin(); hb != hist.end(); ++hb){
        int b = hb->first;
        int lo = b, hi = b;
        if(b >= first25kb){ lo = std::max(first25kb, b - half); hi = b + half; }
        std::vector<long> pooled(CMAX + 2, 0);
        for(auto it = hist.lower_bound(lo); it != hist.end() && it->first <= hi; ++it)
            for(auto kc = it->second.begin(); kc != it->second.end(); ++kc)
                pooled[std::min(std::max(kc->first, 0), CMAX + 1)] += kc->second;
        std::vector<long> T(CMAX + 2, 0);
        long run = 0;
        for(int c = CMAX + 1; c >= 0; --c){ run += pooled[c]; T[c] = run; }
        tail[b] = T;
    }
}

// Empirical p-value; uses the bin itself or the nearest lower bin with NC data (as the normal background does); 1.0 if none
inline double Pval(const std::map<int, std::vector<long> >& tail, int bin, int count){
    if(tail.empty()) return 1.0;
    auto it = tail.upper_bound(bin);
    if(it == tail.begin()) return 1.0;
    --it;
    const std::vector<long>& T = it->second;
    if(T.empty() || T[0] == 0) return 1.0;
    int c = std::min(std::max(count, 0), CMAX + 1);
    return (T[c] + 1.0) / (T[0] + 1.0);
}

} // namespace EmpNC

#endif // HCT_PROXDET_INC_EMPP_H_
