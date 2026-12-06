// Landscape measures for each move: random-walk autocorrelation and a local-optimum sample.
// Usage: landscape <instance path without extension> <dist: euc|man|explicit> <samples> <out.csv> [moves] [--no-walk]
//   <samples> = number of local-search descents per move. --no-walk skips the random walk (walk, r1, corr_len are written as NaN);
//   the local-optimum sample then starts from a different random-number state, so it is an independent replicate of the default run.
#define main q2main
#include "q2ga.cpp"
#undef main

vector<int> randomTour() { vector<int> t(n); iota(t.begin(), t.end(), 0); for (int k = n-1; k > 0; k--) swap(t[k], t[(int)(rnd()*(k+1))]); return t; }

// one random neighbour of t under move m (any gain); returns gain applied
double randomStep(vector<int>& t, Move m) {
    while (true) { int x = (int)(rnd()*n), y = (int)(rnd()*n); if (m == OROPT) OL = rnd() < 0.5 ? 2 : 3;
        double g; bool e; int I, J; if (!evalMove(t, m, x, y, false, g, e, I, J)) continue;
        applyMove(t, m, I, J, false); return g; }
}

// first-improvement descent with a full systematic scan; stops when a full pass finds no improving move
void descend(vector<int>& t, Move m) {
    bool improved = true;
    while (improved) { improved = false; int off = (int)(rnd()*n);
        for (int a = 0; a < n; a++) { int x = (a + off) % n;
            for (int b = 0; b < n; b++) { int y = b;
                int Ls = (m == OROPT) ? 2 : 1;
                for (int li = 0; li < Ls; li++) { if (m == OROPT) OL = 2 + li;
                    double g; bool e; int I, J; if (!evalMove(t, m, x, y, false, g, e, I, J)) continue;
                    if (g > ACCEPS) { applyMove(t, m, I, J, false); improved = true; } } } } }
}

vector<long long> edgeKeys(const vector<int>& t) {
    vector<long long> k(n);
    for (int p = 0; p < n; p++) { int a = t[p], b = t[(p+1)%n]; if (!ASYM && a > b) swap(a, b); k[p] = (long long)a * n + b; }
    sort(k.begin(), k.end()); return k;
}
double overlap(const vector<long long>& A, const vector<long long>& B) {
    size_t i = 0, j = 0; int c = 0; while (i < A.size() && j < B.size()) { if (A[i] == B[j]) { c++; i++; j++; } else if (A[i] < B[j]) i++; else j++; }
    return (double)c / n;
}
double pearson(const vector<double>& x, const vector<double>& y) {
    double mx = meanv(x), my = meanv(y), sxy = 0, sxx = 0, syy = 0;
    for (size_t i = 0; i < x.size(); i++) { sxy += (x[i]-mx)*(y[i]-my); sxx += (x[i]-mx)*(x[i]-mx); syy += (y[i]-my)*(y[i]-my); }
    return (sxx > 0 && syy > 0) ? sxy / sqrt(sxx*syy) : 0;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 2; }
    string base = argv[1]; DISTM = argv[2]; int S = stoi(argv[3]); string out = argv[4];
    string mlist = "swap,ins,2opt,oropt"; bool walk = true;
    for (int a = 5; a < argc; a++) { string s = argv[a]; if (s == "--no-walk") walk = false; else mlist = s; }
    ACCEPS = DISTM == "float" ? 1e-9 : 0.5;
    if (!loadInstance(base)) { fprintf(stderr, "cannot load %s\n", base.c_str()); return 1; }
    string inst = fs::path(base).filename().string();
    map<string, Move> mv = {{"swap",SWAP},{"2opt",OPT2},{"rev",REV},{"ins",INS},{"oropt",OROPT}};
    bool header = !fs::exists(out); FILE* f = fopen(out.c_str(), "a");
    if (header) fprintf(f, "inst,dist,n,move,walk,r1,corr_len,samples,lo_mean,lo_min,lo_sd,distinct,pair_overlap,fdc,overlap_best,desc_sec\n");
    for (auto& ms : split(mlist)) { Move m = mv[ms]; rng.seed(12345);
        // random walk
        int W = walk ? max(100000, 500 * n) : 0; double r1 = NAN, cl = NAN;
        if (walk) { vector<int> t = randomTour(); double L = tourLength(t);
            for (int k = 0; k < 2000; k++) L -= randomStep(t, m);
            vector<double> fs_; fs_.reserve(W); for (int k = 0; k < W; k++) { L -= randomStep(t, m); fs_.push_back(L); }
            vector<double> a(fs_.begin(), fs_.end()-1), b(fs_.begin()+1, fs_.end()); r1 = pearson(a, b);
            cl = (r1 > 0 && r1 < 1) ? -1.0 / log(r1) : NAN; }
        // local optima
        vector<vector<long long>> E; vector<double> len; set<vector<long long>> uniq; vector<vector<int>> tours;
        auto t0 = chrono::steady_clock::now();
        for (int s = 0; s < S; s++) { vector<int> u = randomTour(); descend(u, m); len.push_back(tourLength(u)); E.push_back(edgeKeys(u)); uniq.insert(E.back()); }
        double dsec = chrono::duration<double>(chrono::steady_clock::now() - t0).count() / S;
        int bi = min_element(len.begin(), len.end()) - len.begin();
        double po = 0; int pc = 0; for (int i = 0; i < S; i++) for (int j = i+1; j < S; j++) { po += overlap(E[i], E[j]); pc++; }
        vector<double> dbest, lens2; double ob = 0; int oc = 0;
        for (int i = 0; i < S; i++) if (i != bi) { double o = overlap(E[i], E[bi]); dbest.push_back(1.0 - o); lens2.push_back(len[i]); ob += o; oc++; }
        fprintf(f, "%s,%s,%d,%s,%d,%.6f,%.3f,%d,%.1f,%.1f,%.1f,%d,%.4f,%.4f,%.4f,%.3f\n", inst.c_str(), DISTM.c_str(), n, ms.c_str(), W, r1, cl, S,
            meanv(len), len[bi], sdv(len), (int)uniq.size(), pc ? po/pc : NAN, pearson(lens2, dbest), oc ? ob/oc : NAN, dsec);
        fflush(f); printf("%s %s %s done (%.2fs/descent)\n", inst.c_str(), DISTM.c_str(), ms.c_str(), dsec); fflush(stdout); }
    fclose(f); return 0;
}
