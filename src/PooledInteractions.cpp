//
//  PooledInteractions.cpp
//  HiCapTools
//
//  Pooled probe-distal calling (see PooledInteractions.h).
//

#include "PooledInteractions.h"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <cstdlib>

namespace {

struct PTest {
    std::string fid;
    std::string chr;
    int ref;        // TSS (features) or probe end (NC)
    int unit;
    int ustart, uend;
    int dist;       // ustart - ref
    bool nc;
    std::vector< int > cnt; // per experiment
};

struct Bg { std::vector< int > bins; std::vector< double > mean, sd; };

// mean / SD of non-zero values per bin (HiCapTools variance formula), smoothed by rolling mean over present bins
// within +- window/2 bins beyond the first 25 kb (by bin number)
Bg MakeBackground(const std::vector< std::pair< int, int > >& binCount, int binsize, int window){
    std::map< int, double > s1, s2; std::map< int, long > n;
    for(auto& bc : binCount){ s1[bc.first] += bc.second; s2[bc.first] += (double)bc.second * bc.second; n[bc.first] += 1; }
    std::vector< int > bins; std::vector< double > m, sd;
    for(auto& kv : n){
        int b = kv.first; double nn = kv.second, mean = s1[b] / nn;
        double var = nn > 1 ? (s2[b] - mean * mean / nn) / (nn - 1) : 0.0;   // as in BackgroundInteractionFrequency.cpp
        bins.push_back(b); m.push_back(mean); sd.push_back(nn > 1 ? std::sqrt(std::max(var, 0.0)) : 0.0);
    }
    Bg out; out.bins = bins; out.mean = m; out.sd = sd;
    int first25kb = (int) std::ceil(25000 / (double) binsize), half = window / 2;
    for(size_t i = 0; i < bins.size(); ++i){
        if(bins[i] < first25kb) continue;
        double am = 0, as = 0; int k = 0;
        for(size_t j = 0; j < bins.size(); ++j){
            if(bins[j] < first25kb) continue;
            if(std::abs(bins[j] - bins[i]) <= half){ am += m[j]; as += sd[j]; ++k; }
        }
        if(k > 0){ out.mean[i] = am / k; out.sd[i] = as / k; }
    }
    return out;
}

double Zval(const Bg& B, int bin, int count){
    auto it = std::upper_bound(B.bins.begin(), B.bins.end(), bin);
    if(it == B.bins.begin()) return -std::numeric_limits< double >::infinity();
    size_t i = (it - B.bins.begin()) - 1;
    double m = B.mean[i], s = B.sd[i];
    if(m == 0 || !(s > 0)) return -std::numeric_limits< double >::infinity();
    return (count - m) / s;
}

// empirical NC null of the pooled score, per distance bin, pooled over the smoothing window
struct ScoreNull {
    std::map< int, std::vector< double > > byBin;   // bin -> NC scores
    std::map< int, std::vector< double > > pooled;  // bin -> sorted pooled scores (cache)
    int first25kb, half; long minNull;
    const std::vector< double >& Pooled(int b){
        auto f = pooled.find(b); if(f != pooled.end()) return f->second;
        std::vector< double > v; int lo = b, hi = b;
        if(b >= first25kb){ lo = std::max(first25kb, b - half); hi = b + half; }
        int maxbin = byBin.empty() ? 0 : byBin.rbegin()->first, step = std::max(1, half);
        while(true){
            v.clear();
            for(auto it = byBin.lower_bound(lo); it != byBin.end() && it->first <= hi; ++it) v.insert(v.end(), it->second.begin(), it->second.end());
            // too few NC tests (long range): widen the window towards longer distances only, until it holds minNull scores.
            // Among tests with >= MinPooledPairs reads, NC scores rise with distance (selection on the read gate), so borrowing
            // from longer distances is conservative while borrowing from shorter distances would be anti-conservative.
            if((long) v.size() >= minNull || hi >= maxbin) break;
            hi += step;
        }
        std::sort(v.begin(), v.end()); return pooled[b] = v;
    }
    double P(int bin, double s){
        // nearest lower bin with NC data
        auto it = byBin.upper_bound(bin); if(it == byBin.begin()) return 1.0; --it;
        const std::vector< double >& v = Pooled(it->first); if(v.empty()) return 1.0;
        size_t ge = v.end() - std::lower_bound(v.begin(), v.end(), s);
        return (ge + 1.0) / (v.size() + 1.0);
    }
};

} // namespace

bool PooledCaller::LoadDigest(){
    std::ifstream in(P.digestFile.c_str());
    if(!in.good()){ pLog << "!!Error!! Pooled calling: cannot open digest file " << P.digestFile << std::endl; return false; }
    std::string line; int skipped = 0;
    while(std::getline(in, line)){
        std::istringstream ss(line); std::string chr; long s, e;
        if(!(ss >> chr >> s >> e)){ ++skipped; continue; } // header lines
        fragStart[chr].push_back((int) s); fragEnd[chr].push_back((int) e);
    }
    for(auto& kv : fragStart){ // make sure each chromosome is in position order
        std::vector< size_t > o(kv.second.size()); for(size_t i = 0; i < o.size(); ++i) o[i] = i;
        std::vector< int >& S = kv.second; std::vector< int >& E = fragEnd[kv.first];
        if(!std::is_sorted(S.begin(), S.end())){
            std::sort(o.begin(), o.end(), [&](size_t a, size_t b){ return S[a] < S[b]; });
            std::vector< int > S2, E2; for(size_t i : o){ S2.push_back(S[i]); E2.push_back(E[i]); } S = S2; E = E2;
        }
    }
    pLog << "Pooled calling: digest read, " << fragStart.size() << " chromosomes, unit size " << P.unitSize << " fragments" << std::endl;
    return true;
}

void PooledCaller::LoadBlacklist(){
    if(P.blacklistFile.empty()) return;
    std::ifstream in(P.blacklistFile.c_str()); std::string line;
    while(std::getline(in, line)){ std::istringstream ss(line); std::string c; int s, e; if(ss >> c >> s >> e) blacklist[c].push_back(std::make_pair(s, e)); }
    for(auto& kv : blacklist) std::sort(kv.second.begin(), kv.second.end());
}

bool PooledCaller::Blacklisted(const std::string& chr, int s, int e) const {
    auto it = blacklist.find(chr); if(it == blacklist.end()) return false;
    for(auto& iv : it->second){ if(iv.first > e) break; if(iv.second >= s) return true; }
    return false;
}

int PooledCaller::UnitOf(const std::string& chr, int pos) const {
    auto it = fragStart.find(chr); if(it == fragStart.end()) return -1;
    const std::vector< int >& S = it->second;
    // junction keys are restriction-fragment starts; +1 tolerates 0-based / 1-based start conventions
    auto u = std::upper_bound(S.begin(), S.end(), pos + 1);
    if(u == S.begin()) return -1;
    return (int)((u - S.begin()) - 1) / P.unitSize;
}

void PooledCaller::Run(std::vector< std::string >& ExperimentNames, std::string BaseFileName, std::string whichchr, PrDes::RENFileInfo& reInfo){
    if(!LoadDigest()) return;
    LoadBlacklist();
    const int NE = ExperimentNames.size();
    bool allchr = whichchr.find("All") != std::string::npos;

    // conditions
    std::vector< std::string > cname; std::vector< std::vector< int > > cexp;
    if(P.conditions.empty()){ for(int e = 0; e < NE; ++e){ cname.push_back(ExperimentNames[e]); cexp.push_back(std::vector< int >(1, e)); } }
    else{
        for(auto& c : P.conditions){
            std::vector< int > idx;
            for(auto& en : c.second){ auto f = std::find(ExperimentNames.begin(), ExperimentNames.end(), en); if(f != ExperimentNames.end()) idx.push_back(f - ExperimentNames.begin()); else pLog << "##Warning## Pooled calling: experiment " << en << " of condition " << c.first << " not found" << std::endl; }
            if(!idx.empty()){ cname.push_back(c.first); cexp.push_back(idx); }
        }
    }
    // one read-pair threshold per condition: it decides which feature x units are tested, which NC units form the null, and so which can be called
    std::vector< int > thr;
    for(size_t c = 0; c < cname.size(); ++c){
        auto o = P.conditionMinPairs.find(cname[c]);
        thr.push_back(o != P.conditionMinPairs.end() ? o->second : (cexp[c].size() > 1 ? P.minPairsPooled : P.minPairsSingle));
        pLog << "Pooled calling: condition " << cname[c] << " (" << cexp[c].size() << " sample(s)): tested and called from >= " << thr.back() << " read pairs" << std::endl;
    }

    // NC probe ends (reference point of NC features, as in the NC background)
    std::map< std::string, int > ncRef;
    for(auto& d : Design_NegCtrl) for(auto& pr : d.second.Probes) if(ncRef.find(pr.feature_id) == ncRef.end()) ncRef[pr.feature_id] = pr.end;

    // pooled tests: feature x unit
    std::vector< PTest > T;
    for(auto& fv : Features){
        const FeatureStruct& F = fv.second;
        bool nc = (F.FeatureType == 3);
        if(F.FeatureType == 0) continue;
        if(!nc && !allchr && F.chr != whichchr) continue;
        int ref = nc ? (ncRef.count(fv.first) ? ncRef[fv.first] : F.end) : F.start;
        std::map< int, std::vector< int > > agg;
        for(auto& j : F.proximities.junctions){
            int u = UnitOf(F.chr, j.first); if(u < 0) continue;
            std::vector< int >& v = agg[u]; if(v.empty()) v.assign(NE, 0);
            for(int e = 0; e < NE; ++e) v[e] += j.second.paircount[e];
        }
        const std::vector< int >& S = fragStart[F.chr]; const std::vector< int >& E = fragEnd[F.chr];
        for(auto& a : agg){
            int i0 = a.first * P.unitSize, i1 = std::min((int) S.size() - 1, i0 + P.unitSize - 1);
            PTest t; t.fid = fv.first; t.chr = F.chr; t.ref = ref; t.unit = a.first; t.ustart = S[i0]; t.uend = E[i1]; t.dist = t.ustart - ref; t.nc = nc; t.cnt = a.second;
            int ad = std::abs(t.dist);
            if(ad <= P.minDistance || ad > P.maxDistance) continue;
            if(t.ref >= t.ustart && t.ref <= t.uend) continue;     // the unit holding the probe itself
            if(Blacklisted(t.chr, t.ustart, t.uend)) continue;
            T.push_back(t);
        }
    }
    long nF = 0, nN = 0; for(auto& t : T) (t.nc ? nN : nF)++;
    pLog << "Pooled calling: " << nF << " feature x unit and " << nN << " NC x unit pairs with reads" << std::endl;

    // per-experiment backgrounds
    std::string asmb = reInfo.genomeAssembly.substr(0, reInfo.genomeAssembly.find_first_of(','));
    std::string stem = BaseFileName + "." + asmb + "." + whichchr + ".Proximities.Probe_Distal.Pooled.";
    // background sums per experiment and bin: per-chromosome runs are merged into a genome-wide result with scripts/merge_pooled.py
    std::ofstream bsum((stem + "BackgroundSums." + reInfo.currTime + ".txt").c_str());
    bsum << "Source\tExperiment\tBin\tN\tSum\tSumSq" << std::endl;
    std::vector< Bg > BG(NE);
    for(int e = 0; e < NE; ++e){
        std::vector< std::pair< int, int > > bc;
        for(auto& t : T){
            bool use = (P.backgroundSource == "NC") ? t.nc : (!t.nc && Features[t.fid].FeatureType == 1);
            if(use && t.cnt[e] > 0) bc.push_back(std::make_pair(std::abs(t.dist) / P.binSize, t.cnt[e]));
        }
        std::map< int, long long > n_, s_, q_;
        for(auto& x : bc){ n_[x.first] += 1; s_[x.first] += x.second; q_[x.first] += (long long) x.second * x.second; }
        for(auto& kv : n_) bsum << P.backgroundSource << '\t' << ExperimentNames[e] << '\t' << kv.first << '\t' << kv.second << '\t' << s_[kv.first] << '\t' << q_[kv.first] << '\n';
        BG[e] = MakeBackground(bc, P.binSize, P.windowSize);
    }
    bsum.close();

    // scores and empirical NC null per condition
    const int NC_ = cname.size();
    std::vector< std::vector< double > > S(NC_, std::vector< double >(T.size(), -std::numeric_limits< double >::infinity()));
    std::vector< std::vector< int > > SUM(NC_, std::vector< int >(T.size(), 0));
    // two NC nulls, both computed: Distance (per distance bin; default) and Global (all NC tests >= 10 kb)
    std::vector< std::vector< double > > PD(NC_, std::vector< double >(T.size(), 1.0)), PG(NC_, std::vector< double >(T.size(), 1.0));
    for(int c = 0; c < NC_; ++c){
        ScoreNull null; null.first25kb = (int) std::ceil(25000 / (double) P.binSize); null.half = P.windowSize / 2; null.minNull = P.minNullSize;
        double rn = std::sqrt((double) cexp[c].size());
        for(size_t i = 0; i < T.size(); ++i){
            int sum = 0; double z = 0; int bin = std::abs(T[i].dist) / P.binSize;
            for(int e : cexp[c]){ sum += T[i].cnt[e]; z += Zval(BG[e], bin, T[i].cnt[e]); }
            SUM[c][i] = sum;
            if(sum >= thr[c] && std::isfinite(z)){ S[c][i] = z / rn; if(T[i].nc) null.byBin[bin].push_back(S[c][i]); }
        }
        std::vector< double > g;
        for(auto& kv : null.byBin) if(kv.first * P.binSize >= 10000) g.insert(g.end(), kv.second.begin(), kv.second.end());
        std::sort(g.begin(), g.end());
        for(size_t i = 0; i < T.size(); ++i){
            if(!(SUM[c][i] >= thr[c] && std::isfinite(S[c][i]))) continue;
            PD[c][i] = null.P(std::abs(T[i].dist) / P.binSize, S[c][i]);
            PG[c][i] = (g.end() - std::lower_bound(g.begin(), g.end(), S[c][i]) + 1.0) / (g.size() + 1.0);
        }
    }
    // which p columns are written: first = p_empirical (used for calls)
    std::vector< std::pair< std::string, std::vector< std::vector< double > >* > > outs;
    if(P.nullMode == "Global") outs = {{"Global", &PG}};
    else if(P.nullMode == "Both") outs = {{"Distance", &PD}, {"Global", &PG}};
    else outs = {{"Distance", &PD}};
    auto colname = [&](size_t k){ return k == 0 ? std::string("_p_empirical") : std::string("_p_global"); };
    auto called = [&](int c, size_t i){ return SUM[c][i] >= thr[c] && std::isfinite(S[c][i]) && (*outs[0].second)[c][i] <= P.callP; };

    // optional: all tests (features and NC) for validation, if the environment variable HICAPTOOLS_POOLED_DUMP names a file
    if(const char* dump = std::getenv("HICAPTOOLS_POOLED_DUMP")){
        std::ofstream d(dump);
        d << "fid\tnc\tchr\tref\tunit_start\tunit_end\tdistance"; for(int e = 0; e < NE; ++e) d << '\t' << ExperimentNames[e]; for(int c = 0; c < NC_; ++c){ d << '\t' << cname[c] << "_score"; for(size_t k = 0; k < outs.size(); ++k) d << '\t' << cname[c] << (k == 0 ? std::string("_p") : colname(k)); } d << std::endl;
        d << std::setprecision(10);
        for(size_t i = 0; i < T.size(); ++i){
            d << T[i].fid << '\t' << T[i].nc << '\t' << T[i].chr << '\t' << T[i].ref << '\t' << T[i].ustart << '\t' << T[i].uend << '\t' << T[i].dist;
            for(int e = 0; e < NE; ++e) d << '\t' << T[i].cnt[e];
            for(int c = 0; c < NC_; ++c){ d << '\t'; if(std::isfinite(S[c][i])) d << S[c][i]; else d << "NA"; for(auto& o : outs) d << '\t' << (*o.second)[c][i]; }
            d << std::endl;
        }
        pLog << "Pooled calling: all tests dumped to " << dump << std::endl;
    }

    // NC tests (identical counts in every per-chromosome run; needed to merge per-chromosome runs)
    {
        std::ofstream nco((stem + "NC." + reInfo.currTime + ".txt").c_str());
        nco << "NC_ID\tChr\tProbe_End\tUnit_Start\tUnit_End\tdistance"; for(int e = 0; e < NE; ++e) nco << '\t' << ExperimentNames[e] << "_SuppPairs"; nco << std::endl;
        for(size_t i = 0; i < T.size(); ++i){
            if(!T[i].nc) continue;
            bool any = false; for(int c = 0; c < NC_; ++c) if(SUM[c][i] >= thr[c]) any = true;
            if(!any) continue;
            nco << T[i].fid << '\t' << T[i].chr << '\t' << T[i].ref << '\t' << T[i].ustart << '\t' << T[i].uend << '\t' << T[i].dist;
            for(int e = 0; e < NE; ++e) nco << '\t' << T[i].cnt[e];
            nco << '\n';
        }
    }

    // output: feature calls table
    std::string fn = stem + reInfo.currTime + ".txt";
    std::ofstream out(fn.c_str());
    // AllInteractions.Pooled: the rows called in at least one condition (same columns)
    std::string fa = BaseFileName + "." + asmb + "." + whichchr + ".AllInteractions.Pooled." + reInfo.currTime + ".txt";
    std::ofstream allp(fa.c_str());
    std::ostringstream hdr;
    hdr << "Feature_ID" << '\t' << "Name" << '\t' << "Feature_Chr" << '\t' << "Feature_Start" << '\t' << "Annotation" << '\t' << "Strand" << '\t'
        << "Interactor_Chr" << '\t' << "Unit_Start" << '\t' << "Unit_End" << '\t' << "distance";
    for(int e = 0; e < NE; ++e) hdr << '\t' << ExperimentNames[e] << "_SuppPairs";
    for(int c = 0; c < NC_; ++c){ hdr << '\t' << cname[c] << "_SumPairs" << '\t' << cname[c] << "_Score"; for(size_t k = 0; k < outs.size(); ++k) hdr << '\t' << cname[c] << colname(k); hdr << '\t' << cname[c] << "_Call"; }
    out << hdr.str() << std::endl; allp << hdr.str() << std::endl;
    long ncalls = 0;
    for(size_t i = 0; i < T.size(); ++i){
        if(T[i].nc) continue;
        bool any = false; for(int c = 0; c < NC_; ++c) if(SUM[c][i] >= thr[c]) any = true;
        if(!any) continue;
        const FeatureStruct& F = Features[T[i].fid];
        std::ostringstream row; row << std::setprecision(6); bool anycall = false;
        row << T[i].fid << '\t' << F.Name << '\t' << T[i].chr << '\t' << T[i].ref << '\t' << F.FeatureType << '\t' << F.strand << '\t'
            << T[i].chr << '\t' << T[i].ustart << '\t' << T[i].uend << '\t' << T[i].dist;
        for(int e = 0; e < NE; ++e) row << '\t' << T[i].cnt[e];
        for(int c = 0; c < NC_; ++c){
            row << '\t' << SUM[c][i] << '\t';
            if(std::isfinite(S[c][i])) row << S[c][i]; else row << "NA";
            for(auto& o : outs) row << '\t' << (*o.second)[c][i];
            bool cl = called(c, i); anycall |= cl; row << '\t' << (cl ? 1 : 0);
        }
        out << row.str() << '\n';
        if(anycall){ allp << row.str() << '\n'; ++ncalls; }
    }
    pLog << "Pooled calls (p <= " << P.callP << ") in any condition: " << ncalls << ", written to " << fa << std::endl;
    pLog << "Pooled calls written to " << fn << std::endl;

    // summary: calls, NC calls and NC-based estimated FDR per threshold and distance band
    std::string fs = stem + "Summary." + reInfo.currTime + ".txt";
    std::ofstream sum(fs.c_str());
    sum << "Condition" << '\t' << "Null" << '\t' << "Distance_band" << '\t' << "p_threshold" << '\t' << "Feature_tests" << '\t' << "Feature_calls" << '\t' << "NC_tests" << '\t' << "NC_calls" << '\t' << "Estimated_FDR" << std::endl;
    const double th[] = {0.05, 0.025, 0.01, 0.005, 0.001, 0.0001};
    const int bands[][2] = {{0, 2000000000}, {10000, 50000}, {50000, 250000}, {250000, 2000000}};
    const char* bname[] = {"all", "10-50kb", "50-250kb", "250kb-2Mb"};
    for(int c = 0; c < NC_; ++c) for(size_t k = 0; k < outs.size(); ++k) for(int b = 0; b < 4; ++b) for(double t : th){
        const std::vector< std::vector< double > >& PV_ = *outs[k].second;
        const std::string nullname = outs[k].first;
        long ft = 0, fc = 0, nt = 0, ncc = 0;
        for(size_t i = 0; i < T.size(); ++i){
            int ad = std::abs(T[i].dist); if(ad < bands[b][0] || ad > bands[b][1]) continue;
            if(SUM[c][i] < thr[c] || !std::isfinite(S[c][i])) continue;
            if(T[i].nc){ ++nt; if(PV_[c][i] <= t) ++ncc; } else { ++ft; if(PV_[c][i] <= t) ++fc; }
        }
        double fdr = (nt > 0 && fc > 0) ? std::min(1.0, (ncc / (double) nt) * ft / (double) fc) : std::numeric_limits< double >::quiet_NaN();
        sum << cname[c] << '\t' << nullname << '\t' << bname[b] << '\t' << t << '\t' << ft << '\t' << fc << '\t' << nt << '\t' << ncc << '\t' << fdr << std::endl;
    }
    pLog << "Pooled calling summary written to " << fs << std::endl;
}
