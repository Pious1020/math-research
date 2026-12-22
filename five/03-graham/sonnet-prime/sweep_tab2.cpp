// Coverage sweep for the prime-window criterion.
// For each H: P = largest prime <= 2H+1, gap = 2H+1-P (g = gap-1).
//  user criterion  : (g+1)^2 <= H            <=> gap^2 <= H
//  weak  (g(g+1)<=H): gap*(gap-1) <= H
//  sharp           : gap <= s_min(H)  (no H-flexible t in [H-g,H]) and g < (1-1/sqrt2) H
// t is H-flexible <=> exists coprime u>v>=1, uv | t, t*u <= H*v.
// t flexible exactly for H >= theta(t) = t + exc(t), exc(t)=min over (u=v+k,v) of t*k/v.
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using namespace std;
typedef long long ll;

int main(int argc, char** argv) {
    ll N = argc > 1 ? atoll(argv[1]) : 1000000;
    ll SMAX = argc > 2 ? atoll(argv[2]) : (ll)(60 * sqrt((double)N)) + 200;
    // sieve primes up to 2N+1
    ll M = 2 * N + 2;
    vector<char> comp(M + 1, 0);
    comp[0] = comp[1] = 1;
    for (ll i = 2; i * i <= M; i++)
        if (!comp[i]) for (ll j = i * i; j <= M; j += i) comp[j] = 1;
    // exc(t)
    const ll INF = LLONG_MAX / 4;
    vector<ll> exc(N + 1, INF);
    for (ll v = 1; v * (v + 1) <= N; v++) {
        for (ll k = 1; (v + k) * k <= SMAX; k++) {
            ll u = v + k;
            if (u * v > N) break;
            if (std::gcd(u, v) != 1) continue;
            for (ll m = 1; m * u * v <= N && m * u * k <= SMAX; m++) {
                ll t = m * u * v;
                ll e = m * u * k;  // = t*k/v
                if (e < exc[t]) exc[t] = e;
            }
        }
    }
    // M[H] = max t with theta(t) <= H
    vector<ll> best(N + 2, 0);
    for (ll t = 1; t <= N; t++)
        if (exc[t] < INF) {
            ll th = t + exc[t];
            if (th <= N) best[th] = max(best[th], t);
        }
    for (ll h = 1; h <= N; h++) best[h] = max(best[h], best[h - 1]);

    ll cntUser = 0, cntWeak = 0, cntSharp = 0, tot = 0;
    vector<ll> failUser, failWeak, failSharp;
    ll maxGap = 0, maxGapH = 0;
    double minRatio = 1e18;
    ll minRatioH = 0;
    for (ll H = 16; H <= N; H++) {
        tot++;
        ll P = 2 * H + 1;
        while (comp[P]) P--;
        ll gap = 2 * H + 1 - P;
        ll g = gap - 1;
        if (gap > maxGap) { maxGap = gap; maxGapH = H; }
        ll smin = best[H] ? H - best[H] : INF;  // exact if <= SMAX
        double ratio = smin >= INF ? 1e9 : (double)smin / sqrt((double)H);
        if (ratio < minRatio) { minRatio = ratio; minRatioH = H; }
        bool okUser = gap * gap <= H;
        bool okWeak = gap * (gap - 1) <= H;
        bool okSharp = (gap <= smin) && ((double)g < (1 - 1 / sqrt(2.0)) * H);
        if (!okUser) { cntUser++; if (failUser.size() < 60) failUser.push_back(H); }
        if (!okWeak) { cntWeak++; if (failWeak.size() < 60) failWeak.push_back(H); }
        if (!okSharp) { cntSharp++; if (failSharp.size() < 60) failSharp.push_back(H); }
    }
    printf("N=%lld  SMAX=%lld  H range [16,N], total %lld\n", N, SMAX, tot);
    printf("max gap(2H+1 - prevprime): %lld at H=%lld\n", maxGap, maxGapH);
    printf("min s_min(H)/sqrt(H) = %.4f at H=%lld\n", minRatio, minRatioH);
    auto pr = [&](const char* nm, ll c, vector<ll>& v) {
        printf("%s fails: %lld  first:", nm, c);
        for (ll h : v) printf(" %lld", h);
        printf("\n");
    };
    pr("user  (g+1)^2<=H     ", cntUser, failUser);
    pr("weak  g(g+1)<=H      ", cntWeak, failWeak);
    pr("sharp gap<=s_min(H)  ", cntSharp, failSharp);
    // small table
    printf("\nH  P  gap  s_min  [user ok? sharp ok?]\n");
    ll TS = argc > 3 ? atoll(argv[3]) : 4, TE = argc > 4 ? atoll(argv[4]) : 4000;
    for (ll H = TS; H <= min(N, TE); H++) {
        ll P = 2 * H + 1;
        while (comp[P]) P--;
        ll gap = 2 * H + 1 - P;
        ll smin = best[H] ? H - best[H] : -1;
        printf("%lld %lld\n", H, smin);
    }
    return 0;
}
