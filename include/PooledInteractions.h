//
//  PooledInteractions.h
//  HiCapTools
//
//  Pooled probe-distal calling ("Pooled Calling = Yes"; the W123 scheme of the 2026 HiCapTools evaluation).
//  Promoter end: unchanged (padded probe window, read anchored at the probe, distance from the TSS).
//  Other end: restriction fragments pooled into units of UnitSize consecutive fragments (fixed groups from the
//  chromosome start, as the CHiCAGO MboI-4 rmap).
//  Per experiment: z = (unit count - mean) / SD against a background built from the non-zero unit counts of
//  promoter features (default) or NC features per distance bin (same bin size, variance formula and smoothing
//  window as the probe-distal background).
//  Per condition (one or more experiments; one experiment = single-sample calling): S = sum(z) / sqrt(n),
//  tested if the summed count >= MinPooledPairs.
//  Error control without multiple-testing correction over all fragments: the NC features are scored identically
//  and p_empirical = (NC tests at that distance with S >= s + 1) / (NC tests at that distance + 1),
//  pooled over the smoothing window, widened towards longer distances where it holds fewer than MinNullSize NC scores (long range; conservative). A summary file reports, per p threshold, the number of
//  feature calls, NC calls and the NC-based estimated FDR.
//

#ifndef HCT_PROXDET_INC_POOLED_H_
#define HCT_PROXDET_INC_POOLED_H_

#include <string>
#include <vector>
#include <map>
#include "Data_Structures.h"
#include "OutStream.h"
#include "ProbeDataStructs.h"

struct PooledParams {
    int unitSize = 4;
    int minPairsSingle = 4;          // read pairs needed in a single-sample condition: a feature x unit is tested, enters the NC null and can be called from this count
    int minPairsPooled = 6;          // summed read pairs needed in a condition of >= 2 samples (same role)
    std::map< std::string, int > conditionMinPairs; // per-condition override (Condition=name:exp1,exp2:N)
    double callP = 0.01;             // p_empirical threshold for a call
    std::string backgroundSource = "Promoter"; // "Promoter" or "NC"
    int minDistance = 1000;          // MinimumJunctionDistance
    int maxDistance = 2000000;
    int binSize = 1000;
    int windowSize = 101;
    std::string nullMode = "Distance";  // "Distance": NC null per distance bin (smoothing window); "Global": one NC null over all distances >= 10 kb; "Both": Distance (p_empirical, used for calls) + p_global
    long minNullSize = 1000;

    std::string digestFile;
    std::string blacklistFile;
    std::vector< std::pair< std::string, std::vector< std::string > > > conditions; // name -> experiment names; empty = one condition per experiment
};

class PooledCaller {
public:
    PooledCaller(OutStream& log, PooledParams p) : pLog(log), P(p) {}
    void Run(std::vector< std::string >& ExperimentNames, std::string BaseFileName, std::string whichchr, PrDes::RENFileInfo& reInfo);

private:
    OutStream& pLog;
    PooledParams P;
    std::map< std::string, std::vector< int > > fragStart, fragEnd; // per chromosome, digest order
    std::map< std::string, std::vector< std::pair< int, int > > > blacklist;

    bool LoadDigest();
    void LoadBlacklist();
    bool Blacklisted(const std::string& chr, int s, int e) const;
    // unit index of the restriction fragment that contains / starts at pos; -1 if not found
    int UnitOf(const std::string& chr, int pos) const;
};

#endif // HCT_PROXDET_INC_POOLED_H_
