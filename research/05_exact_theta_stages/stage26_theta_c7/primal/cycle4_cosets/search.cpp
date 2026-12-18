// One-conflict baselines for unrestricted complete cosets. All coordinates use F_7.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

using namespace std;
constexpr int points = 2401;
using Vector = array<int, 4>;
using Checks = array<array<int, 7>, 4>;
static short difference[points][points];
static uint8_t conflict[points][points];
int encode(Vector x) {return ((x[0]*7 + x[1])*7 + x[2])*7 + x[3];}
int mod(int x) {return (x%7 + 7)%7;}

void initialize() {
    array<Vector, points> coordinates;
    for (int i = 0; i < points; i++) coordinates[i] = {i/343, i/49%7, i/7%7, i%7};
    for (int i = 0; i < points; i++) for (int j = 0; j < points; j++) {
        Vector diff;
        for (int k = 0; k < 4; k++) diff[k] = mod(coordinates[i][k] - coordinates[j][k]);
        difference[i][j] = encode(diff);
    }
}

array<bool, points> forbidden(const Checks &checks) {
    array<bool, points> bad{};
    int zeros = 0;
    for (int i = 0; i < 2187; i++) {
        Vector image{};
        int word = i;
        for (int j = 0; j < 7; j++) {
            int digit = word%3 - 1;
            word /= 3;
            for (int k = 0; k < 4; k++) image[k] += digit * checks[k][j];
        }
        for (int &v : image) v = mod(v);
        int label = encode(image);
        bad[label] = true;
        zeros += label == 0;
    }
    if (zeros != 1) abort();
    return bad;
}

struct Trial {int errors = 100; vector<int> positions;};
Trial exchange(const array<bool, points> &bad, int goal, int steps, uint32_t seed) {
    vector<int> allowed;
    for (int i = 1; i < points; i++) if (!bad[i]) allowed.push_back(i);
    mt19937 random(seed);
    shuffle(allowed.begin(), allowed.end(), random);
    const int n = allowed.size(), count = goal-1;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) conflict[i][j] = bad[difference[allowed[i]][allowed[j]]];
    Trial best;
    vector<int> selected(count), tabu(n), cost(n);
    vector<bool> picked(n);
    int energy = 0, stale = 100000;
    for (int step = 0; step < steps; step++) {
        if (stale > 250) {
            fill(cost.begin(), cost.end(), 0);
            fill(picked.begin(), picked.end(), false);
            for (int j = 0; j < count; j++) {
                int v;
                do {v = random()%n;} while (picked[v]);
                selected[j] = v;
                picked[v] = true;
                for (int w = 0; w < n; w++) cost[w] += conflict[v][w];
            }
            energy = 0;
            for (int v : selected) energy += cost[v]-1;
            energy /= 2;
            stale = 0;
        }
        if (energy < best.errors) {
            best.errors = energy;
            best.positions = {0};
            for (int v : selected) best.positions.push_back(allowed[v]);
            if (energy == 0) return best;
            stale = 0;
        }
        vector<int> conflicted;
        for (int j = 0; j < count; j++) if (cost[selected[j]] > 1) conflicted.push_back(j);
        int slot = conflicted[random()%conflicted.size()], old = selected[slot];
        int contacts = cost[old]-1;
        for (int w = 0; w < n; w++) cost[w] -= conflict[old][w];
        tabu[old] = step + 4 + int(random()%10);
        picked[old] = false;
        int choice = -1, cheapest = count+1, ties = 0;
        for (int w = 0; w < n; w++) {
            if (picked[w] || (tabu[w] > step && energy - contacts + cost[w] >= best.errors)) continue;
            if (cost[w] < cheapest) {cheapest = cost[w]; choice = w; ties = 1;}
            else if (cost[w] == cheapest && random()%++ties == 0) choice = w;
        }
        if (choice < 0) abort();
        selected[slot] = choice;
        picked[choice] = true;
        energy += cheapest - contacts;
        for (int w = 0; w < n; w++) cost[w] += conflict[choice][w];
        stale++;
    }
    return best;
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int goal = atoi(argv[1]), steps = atoi(argv[2]);
    uint32_t seed = strtoul(argv[3], nullptr, 10);
    initialize();
    int id;
    Checks checks;
    while (cin >> id) {
        for (auto &row : checks) for (int &value : row) cin >> value;
        auto bad = forbidden(checks);
        auto best = exchange(bad, goal, steps, seed + 2654435761u*id);
        cout << id << ' ' << count(bad.begin(), bad.end(), true)-1 << ' ' << best.errors;
        for (int point : best.positions) cout << ' ' << point;
        cout << endl;
    }
}
