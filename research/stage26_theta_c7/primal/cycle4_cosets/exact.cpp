// Decision and local extension in the unrestricted complete-coset compatibility graph.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using namespace std;
constexpr int points = 2401, blocks = (points + 63) / 64;
using Bits = array<uint64_t, blocks>;
using Checks = array<array<int, 7>, 4>;
using Forbidden = array<bool, points>;
static short difference[points][points];

void initialize_differences() {
    array<array<int, 4>, points> coordinates;
    for (int i = 0; i < points; i++) coordinates[i] = {i/343, i/49%7, i/7%7, i%7};
    for (int i = 0; i < points; i++) for (int j = 0; j < points; j++) {
        int value = 0;
        for (int k = 0; k < 4; k++) value = 7*value + (7 + coordinates[i][k] - coordinates[j][k])%7;
        difference[i][j] = value;
    }
}

Forbidden forbidden_differences(const Checks &checks) {
    Forbidden bad{};
    int zeros = 0;
    for (int index = 0; index < 2187; index++) {
        int word = index, code = 0;
        array<int, 4> image{};
        for (int j = 0; j < 7; j++) {
            int digit = word%3 - 1;
            word /= 3;
            for (int k = 0; k < 4; k++) image[k] += digit * checks[k][j];
        }
        for (int value : image) code = 7*code + (value%7 + 7)%7;
        bad[code] = true;
        zeros += code == 0;
    }
    if (zeros != 1) abort();
    return bad;
}

void remove(Bits &set, int v) { set[v/64] &= ~(uint64_t(1) << (v%64)); }
void insert(Bits &set, int v) { set[v/64] |= uint64_t(1) << (v%64); }
enum class Verdict {excluded, witness, unresolved};

struct Search {
    array<Bits, points> neighbors{};
    array<int, points> index;
    vector<int> labels, solution;
    Bits available{};
    int used = 0, target;
    long long visits = 0, limit;

    Search(const Forbidden &bad, const vector<int> &seed, int goal, long long budget): target(goal), limit(budget) {
        index.fill(-1);
        for (int v = 0; v < points; v++) {
            bool allowed = all_of(seed.begin(), seed.end(), [&](int s) { return !bad[difference[v][s]]; });
            if (allowed) labels.push_back(v);
        }
        vector<pair<int, int>> degrees;
        for (int v : labels) {
            int degree = 0;
            for (int w : labels) degree += !bad[difference[v][w]];
            degrees.emplace_back(-degree, v);
        }
        sort(degrees.begin(), degrees.end());
        for (int i = 0; i < int(labels.size()); i++) {
            labels[i] = degrees[i].second;
            index[labels[i]] = i;
            insert(available, i);
        }
        for (int i = 0; i < int(labels.size()); i++) for (int j = 0; j < int(labels.size()); j++) {
            if (!bad[difference[labels[i]][labels[j]]]) insert(neighbors[i], j);
        }
        used = (labels.size() + 63)/64;
    }

    Verdict visit(Bits open, vector<int> &path) {
        if (++visits > limit) return Verdict::unresolved;
        if (int(path.size()) == target) { solution = path; return Verdict::witness; }
        array<short, points> order{}, color_bound{};
        int length = 0, colors = 0;
        Bits left = open;
        while (true) {
            int first = 0;
            while (first < used && !left[first]) first++;
            if (first == used) break;
            colors++;
            Bits eligible = left;
            for (int block = first; block < used; block++) while (eligible[block]) {
                int v = 64*block + countr_zero(eligible[block]);
                order[length] = v;
                color_bound[length++] = colors;
                remove(eligible, v);
                remove(left, v);
                for (int j = block; j < used; j++) eligible[j] &= ~neighbors[v][j];
            }
        }
        for (int i = length-1; i >= 0; i--) {
            if (int(path.size()) + color_bound[i] < target) break;
            int v = order[i];
            Bits child{};
            for (int j = 0; j < used; j++) child[j] = open[j] & neighbors[v][j];
            path.push_back(labels[v]);
            auto result = visit(child, path);
            path.pop_back();
            if (result != Verdict::excluded) return result;
            remove(open, v);
        }
        return Verdict::excluded;
    }

    Verdict visit_root(vector<int> path) {return visit(available, path);}

    // Classify a putative clique by its first unoriented pair difference.
    // Translation puts that pair at {0,d}. Once tested, +/-d can be deleted.
    Verdict visit_pair_types(int &open_types, long long &total_visits) {
        vector<pair<int, int>> order;
        for (int d : labels) if (d < difference[0][d]) {
            int common = 0;
            for (uint64_t word : neighbors[index[d]]) common += popcount(word);
            order.emplace_back(common, d);
        }
        sort(order.begin(), order.end());
        for (auto [degree, d] : order) {
            visits = 0;
            Bits open{};
            for (int k = 0; k < used; k++) open[k] = available[k] & neighbors[index[d]][k];
            vector<int> path = {0, d};
            auto verdict = visit(open, path);
            total_visits += visits;
            if (verdict == Verdict::witness) return verdict;
            open_types += verdict == Verdict::unresolved;
            remove(available, index[d]);
            remove(available, index[difference[0][d]]);
            for (int v : labels) {
                int i = index[v], j = index[difference[v][d]];
                if (j >= 0) { remove(neighbors[i], j); remove(neighbors[j], i); }
            }
        }
        return open_types ? Verdict::unresolved : Verdict::excluded;
    }
};

void print_witness(int id, const Search &s) {
    cout << id << " witness " << s.visits;
    for (int point : s.solution) cout << ' ' << point;
    cout << endl;
}

void test_cores(const Forbidden &bad, int id, int target, long long limit) {
    array<int, 11> near;
    for (int &point : near) cin >> point;
    int tested = 0, unresolved = 0;
    long long total_nodes = 0;
    for (int i = 0; i < 11; i++) for (int j = 0; j < i; j++) for (int k = 0; k < j; k++) {
        vector<int> core = {near[i], near[j], near[k]};
        if (bad[difference[core[0]][core[1]]] || bad[difference[core[0]][core[2]]] || bad[difference[core[1]][core[2]]]) continue;
        Search s(bad, core, target, limit);
        auto outcome = s.visit_root(core);
        tested++;
        total_nodes += s.visits;
        if (outcome == Verdict::unresolved) unresolved++;
        if (outcome == Verdict::witness) { print_witness(id, s); return; }
    }
    cout << id << " core_results " << tested << ' ' << unresolved << ' ' << total_nodes << endl;
}

int main(int argc, char **argv) {
    if (argc != 3 && argc != 4) return 2;
    long long limit = atoll(argv[1]);
    int target = atoi(argv[2]);
    string mode = argc == 4 ? argv[3] : "root";
    initialize_differences();
    int id;
    Checks checks;
    while (cin >> id) {
        for (auto &row : checks) for (int &value : row) cin >> value;
        auto bad = forbidden_differences(checks);
        if (mode == "cores") { test_cores(bad, id, target, limit); continue; }
        Search s(bad, {0}, target, limit);
        int open_types = 0;
        long long total_visits = 0;
        auto outcome = mode == "pairs" ? s.visit_pair_types(open_types, total_visits) : s.visit_root({0});
        if (outcome == Verdict::witness) { print_witness(id, s); continue; }
        cout << id << ' ' << (outcome == Verdict::excluded ? "excluded" : "unresolved");
        if (mode == "pairs") cout << ' ' << open_types << ' ' << total_visits;
        else cout << ' ' << s.visits;
        cout << endl;
    }
}
