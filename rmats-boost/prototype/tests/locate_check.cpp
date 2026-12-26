// Exhaustive check on random small genes: inside one (start cell, end cell) pair locate_exon never changes.
#include "../src/locate.hpp"
#include <random>
int main() {
    std::mt19937 r(12345); long n = 0, bad = 0;
    for (int it = 0; it < 3000; it++) {
        std::set<Span> S; int k = 1 + r() % 6, a = 1 + r() % 12; for (int i = 0; i < k; i++) { long b = 20 + r() % 80; S.insert({b, b + r() % 40}); }
        vector<Span> ex(S.begin(), S.end()); Cells C; C.build(ex, a);
        for (long s = 1; s < 150; s++) for (long e = s; e < s + 45; e++) {
            uint32_t cs = Cells::cell(C.s, s), ce = Cells::cell(C.e, e); long ms = cs ? C.s[cs - 1] : C.s[0] - 1, me = ce ? C.e[ce - 1] : C.e[0] - 1;
            n++; if (!(locate_exon(s, e, a, ex) == locate_exon(ms, me, a, ex))) bad++;
        }
    }
    printf("locate cells: %ld lookups on 3000 random genes, %ld differ: %s\n", n, bad, bad ? "FAIL" : "PASS"); return bad != 0;
}
