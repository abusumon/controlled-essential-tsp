// Exact tests for q2ga move gains and the ATSP essential-arc check.
#define main q2main
#include "../src/q2ga.cpp"
#undef main
int fails = 0;
void gainTest(const string& label) {
    vector<int> t(n); iota(t.begin(), t.end(), 0); for (int k = n-1; k > 0; k--) swap(t[k], t[(int)(rnd()*(k+1))]);
    ess.assign((size_t)n*n, 0);
    for (Move m : {SWAP, OPT2, REV, INS, OROPT}) { int tested = 0; double worst = 0;
        for (int it = 0; it < 20000; it++) { int x = (int)(rnd()*n), y = (int)(rnd()*n); if (m == OROPT) OL = rnd() < 0.5 ? 2 : 3;
            double g; bool e; int I, J; if (!evalMove(t, m, x, y, false, g, e, I, J)) continue;
            double before = tourLength(t); vector<int> u = t; applyMove(u, m, I, J, false);
            vector<char> seen(n,0); for (int c : u) { if (seen[c]) { printf("INVALID TOUR %s move %d\n", label.c_str(), m); fails++; return; } seen[c] = 1; }
            double err = fabs((before - tourLength(u)) - g); worst = max(worst, err); tested++;
            if (it % 3 == 0) t = u; }
        bool ok = worst < 1e-6 * max(1.0, tourLength(t)); if (!ok) fails++;
        printf("%-22s move=%d tested=%5d maxerr=%.3g %s\n", label.c_str(), (int)m, tested, worst, ok ? "OK" : "FAIL"); }
}
int main() {
    rng.seed(7);
    DISTM = "float"; loadInstance("inputs/kroA100"); gainTest("kroA100 float");
    DISTM = "euc"; loadInstance("inputs/kroA100"); gainTest("kroA100 euc");
    DISTM = "man"; loadInstance("inputs/kroA100"); gainTest("kroA100 man");
    loadInstance("inputs/pr226"); gainTest("pr226 man");
    loadInstance("inputs/atsp/ftv33"); gainTest("ftv33 atsp");
    loadInstance("inputs/atsp/rbg323"); gainTest("rbg323 atsp");
    loadInstance("inputs/atsp/br17"); gainTest("br17 atsp");
    // Test 4: EM essential-arc check on ATSP: an essential arc strictly inside the reversed segment must block 2-opt/rev
    loadInstance("inputs/atsp/ftv33"); vector<int> t(n); iota(t.begin(), t.end(), 0); ess.assign((size_t)n*n, 0);
    ess[t[5] + t[6]*n] = 1; double g; bool e; int I, J;
    evalMove(t, OPT2, 2, 10, true, g, e, I, J); printf("ATSP 2opt internal essential arc blocks: %s\n", !e ? "OK" : "FAIL"); fails += e;
    evalMove(t, REV, 3, 10, true, g, e, I, J); printf("ATSP rev internal essential arc blocks: %s\n", !e ? "OK" : "FAIL"); fails += e;
    evalMove(t, OPT2, 10, 20, true, g, e, I, J); printf("ATSP 2opt away from essential arc allowed: %s\n", e ? "OK" : "FAIL"); fails += !e;
    ASYM = false; evalMove(t, OPT2, 2, 10, true, g, e, I, J); printf("symmetric 2opt ignores internal arc (old rule): %s\n", e ? "OK" : "FAIL"); fails += !e;
    printf(fails ? "FAILURES: %d\n" : "ALL TESTS PASSED\n", fails); return fails != 0;
}
