#include "SLAB.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <set>
#include <memory>
#include <omp.h>
#include "roaring.hh"
#include <sstream>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>
#include <unordered_set>
#include <mutex>
#include <map>
#include <numeric>
#include <limits>
#include <thread>

using namespace std;
using Roaring = roaring::Roaring;


vector<vector<int32_t>> rank_data;
size_t M, N;


void read_ranks_from_binary(const string& filename, int N, int M) {
  ifstream file(filename, ios::binary);
  if (!file) throw runtime_error("Failed to open file: " + filename);
  rank_data.resize(N, vector<int32_t>(M));
  for (int site = 0; site < N; ++site) {
    file.read(reinterpret_cast<char*>(rank_data[site].data()), M * sizeof(int32_t));
  }
}

int32_t get_rank(int site, int haplotype) {
  return rank_data[site][haplotype];
}


struct Block {
    uint32_t site_start;
    uint32_t site_end;
    uint32_t phys_start;
    uint32_t phys_end;
    double genetic_start;
    double genetic_end;
    Roaring haplotypes_roaring;
    vector<int32_t> haplotypes;
    string id;
    size_t degree = 0;
    uint32_t int_id;  // For LC mode

    pair<int32_t, int32_t> get_rank_interval(int site, const vector<vector<int32_t>>& rank_data) const {
        if (haplotypes.empty()) return make_pair(0, 0);
        int32_t min_rank = rank_data[site][haplotypes.front()];
        int32_t max_rank = rank_data[site][haplotypes.back()];
        return make_pair(min_rank, max_rank);
    }

    pair<int32_t, int32_t> get_haplotype_ranks(int site) const {
        if (haplotypes.empty()) return make_pair(0, 0);
        int32_t first_rank = ::get_rank(site, haplotypes.front());
        int32_t last_rank = ::get_rank(site, haplotypes.back());
        return make_pair(first_rank, last_rank);
    }
};


vector<string> read_vcf_samples(const string& vcf_file, size_t &site_count) {
    ifstream file(vcf_file);
    string line;
    vector<string> samples;
    site_count = 0;

    while (getline(file, line)) {
        if (line.substr(0, 6) == "#CHROM") {
            istringstream iss(line);
            string token;
            for (int i = 0; i < 9; ++i) iss >> token;
            while (iss >> token) {
                samples.push_back(token);
            }
        } else if (line[0] != '#') {
            ++site_count;
        }
    }
    return samples;
}

unordered_map<string, uint32_t> create_haplotype_map(const vector<string>& samples) {
    unordered_map<string, uint32_t> haplotype_map;
    uint32_t current_id = 0;

    for (const auto& sample : samples) {
        haplotype_map[sample + "-0"] = current_id++;
        haplotype_map[sample + "-1"] = current_id++;
    }

    return haplotype_map;
}


vector<Block> read_blocks_mapped(const string& filename,
                               const unordered_map<string, uint32_t>& haplotype_map) {
    ifstream file(filename);
    vector<Block> blocks;
    string line;
    uint32_t block_id = 0;

    while (getline(file, line)) {
        Block block;
        istringstream iss(line);
        string token;

        iss >> block.site_start >> block.site_end
            >> block.phys_start >> block.phys_end
            >> block.genetic_start >> block.genetic_end;

        block.id = "block_" + to_string(block_id);
        block.int_id = block_id++;

        for (int col = 6; col < 9; ++col) iss >> token;

        while (iss >> token) {
            auto it = haplotype_map.find(token);
            if (it != haplotype_map.end()) {
                block.haplotypes_roaring.add(it->second);
                block.haplotypes.push_back(it->second);
            }
        }
        blocks.push_back(move(block));
    }

    return blocks;
}

vector<pair<uint32_t, uint32_t>> find_allowable_intervals(int k, int T, const Block& block, size_t start_idx = 0, size_t end_idx = SIZE_MAX) {
    if (end_idx == SIZE_MAX) end_idx = block.haplotypes.size() - 1;
    if (start_idx > end_idx) return {};

    uint32_t first_hap = block.haplotypes[start_idx];
    uint32_t last_hap = block.haplotypes[end_idx];

    uint32_t first_k = get_rank(k, first_hap);
    uint32_t last_k = get_rank(k, last_hap);
    uint32_t first_kT = get_rank(T, first_hap);
    uint32_t last_kT = get_rank(T, last_hap);

    uint32_t len_k = last_k - first_k;
    uint32_t len_kT = last_kT - first_kT;

    if (len_k == len_kT) {
        return {make_pair(first_kT, last_kT)};
    }

    size_t mid_idx = start_idx + (end_idx - start_idx) / 2;
    auto left = find_allowable_intervals(k, T, block, start_idx, mid_idx);
    auto right = find_allowable_intervals(k, T, block, mid_idx + 1, end_idx);

    left.insert(left.end(), right.begin(), right.end());
    if (left.empty()) return {};

    vector<pair<uint32_t, uint32_t>> merged = {left[0]};
    for (size_t i = 1; i < left.size(); ++i) {
        if (left[i].first <= merged.back().second + 1) {
            merged.back().second = max(merged.back().second, left[i].second);
        } else {
            merged.push_back(left[i]);
        }
    }
    return merged;
}


enum OverlapConstraint {
    SITE_OVERLAP = 1,
    PHYSICAL_OVERLAP = 2,
    GENETIC_OVERLAP = 4,
    ANY_OVERLAP = SITE_OVERLAP | PHYSICAL_OVERLAP | GENETIC_OVERLAP,
    ALL_OVERLAP = 8
};

bool check_overlap(const Block& a, const Block& b, uint8_t constraints,
                  int min_site, int min_phys, double min_genetic) {
    bool site_ok = !(constraints & SITE_OVERLAP);
    bool phys_ok = !(constraints & PHYSICAL_OVERLAP);
    bool genetic_ok = !(constraints & GENETIC_OVERLAP);

    if (constraints & SITE_OVERLAP) {
        int site_overlap = int(min(a.site_end, b.site_end)) - int(max(a.site_start, b.site_start));
        site_ok = (site_overlap >= min_site);
    }

    if (constraints & PHYSICAL_OVERLAP) {
        int phys_overlap = int(min(a.phys_end, b.phys_end)) - int(max(a.phys_start, b.phys_start));
        phys_ok = (phys_overlap >= min_phys);
    }

    if (constraints & GENETIC_OVERLAP) {
        double genetic_overlap = min(a.genetic_end, b.genetic_end) - max(a.genetic_start, b.genetic_start);
        genetic_ok = (genetic_overlap >= min_genetic);
    }

    if (constraints & ALL_OVERLAP) {
        return site_ok && phys_ok && genetic_ok;
    }

    return site_ok || phys_ok || genetic_ok;
}

class DisjointSet {
    vector<size_t> parent;
public:
    DisjointSet(size_t n) : parent(n) {
        for (size_t i = 0; i < n; ++i) parent[i] = i;
    }

    size_t find(size_t u) {
        while (parent[u] != u) {
            parent[u] = parent[parent[u]];
            u = parent[u];
        }
        return u;
    }

    void unite(size_t u, size_t v) {
        size_t root_u = find(u);
        size_t root_v = find(v);
        if (root_u != root_v) {
            parent[root_v] = root_u;
        }
    }
};

vector<unordered_set<uint32_t>> get_adjancey_list(vector<Block>& blocks) {
    vector<unordered_set<uint32_t>> connections(blocks.size());

    multimap<uint32_t, uint32_t> site_start_index;
    for (uint32_t i = 0; i < blocks.size(); ++i) {
        site_start_index.insert({blocks[i].site_start, i});
    }

    #pragma omp parallel for schedule(dynamic)
    for (uint32_t i = 0; i < blocks.size(); ++i) {
        const Block& current = blocks[i];
        
        auto candidate_it = site_start_index.lower_bound(current.site_start);
        auto candidate_end = site_start_index.upper_bound(current.site_end);
        
        for (auto it = candidate_it; it != candidate_end; ++it) {
            uint32_t j = it->second;
            if (i == j) continue;
            
            const Block& candidate = blocks[j];
            
            if (candidate.site_end < current.site_start) continue;
            
            bool any_hap_shared = (blocks[i].haplotypes_roaring & blocks[j].haplotypes_roaring).cardinality() >= 1;
            if (any_hap_shared && candidate.site_start <= current.site_end && candidate.site_end >= current.site_end) {
                connections[i].insert(j);
            }
        }
    }

    return connections;
}

vector<vector<uint32_t>> find_connected_components(vector<Block>& blocks,
                                                uint32_t min_shared,
                                                uint8_t constraints,
                                                uint32_t min_site = 1,
                                                uint32_t min_phys = 1000,
                                                double min_genetic = 0.001) {
    DisjointSet dset(blocks.size());

    multimap<uint32_t, uint32_t> site_start_index;
    for (uint32_t i = 0; i < blocks.size(); ++i) {
        site_start_index.insert({blocks[i].site_start, i});
    }

    #pragma omp parallel
    {
        vector<pair<uint32_t, uint32_t>> local_edges;

        #pragma omp for schedule(dynamic) nowait
        for (uint32_t i = 0; i < blocks.size(); ++i) {
            const Block& current = blocks[i];
            
            auto candidate_it = site_start_index.lower_bound(current.site_start);
            auto candidate_end = site_start_index.upper_bound(current.site_end);
            
            for (auto it = candidate_it; it != candidate_end; ++it) {
                uint32_t j = it->second;
                if (j <= i) continue;
                
                const Block& candidate = blocks[j];
                
                if (candidate.site_end < current.site_start) continue;
                
                bool haplotype_shared = (blocks[i].haplotypes_roaring & blocks[j].haplotypes_roaring).cardinality() >= min_shared;
                if (!haplotype_shared) continue;
                
                bool position_overlap = check_overlap(blocks[i], blocks[j], constraints, min_site, min_phys, min_genetic);
                if (haplotype_shared && position_overlap) {
                    local_edges.emplace_back(i, j);
                }
            }
        }

        #pragma omp critical
        {
            for (auto& e : local_edges) {
                uint32_t i = e.first;
                uint32_t j = e.second;
                dset.unite(i, j);
                blocks[i].degree++;
                blocks[j].degree++;
            }
        }
    }

    unordered_map<uint32_t, vector<uint32_t>> components;
    for (uint32_t i = 0; i < blocks.size(); ++i)
        components[dset.find(i)].push_back(i);

    vector<vector<uint32_t>> result;
    for (auto& [root, members] : components)
        result.push_back(members);
    return result;
}

static inline void make_local_index(const vector<uint32_t>& blocks_list,
                                    unordered_map<uint32_t, uint32_t>& to_local) {
    to_local.reserve(blocks_list.size() * 2);
    for (uint32_t i = 0; i < blocks_list.size(); ++i) to_local[blocks_list[i]] = i;
}

pair<vector<uint32_t>, vector<uint32_t>> find_max_clique(
    const vector<Block>& blocks,
    const vector<uint32_t>& component,
    const vector<unordered_set<uint32_t>>& any_con,
    double min_genetic_length = 0.0) {
    
    struct Ev { uint32_t pos; bool is_start; uint32_t b; };
    vector<Ev> events;
    events.reserve(component.size() * 2);
    
    for (auto idx : component) {
        events.push_back({blocks[idx].site_start, true, idx});
        events.push_back({blocks[idx].site_end, false, idx});
    }
    
    sort(events.begin(), events.end(), [](const Ev& a, const Ev& b){
        if (a.pos != b.pos) return a.pos < b.pos;
        return (!a.is_start) && b.is_start ? false : (a.is_start && !b.is_start ? true : a.b < b.b);
    });

    vector<uint32_t> active;
    active.reserve(component.size());
    unordered_map<uint32_t, uint32_t> pos_in_active;
    pos_in_active.reserve(component.size() * 2);

    auto add_active = [&](uint32_t b){
        pos_in_active[b] = (uint32_t)active.size();
        active.push_back(b);
    };
    
    auto remove_active = [&](uint32_t b){
        auto it = pos_in_active.find(b);
        if (it == pos_in_active.end()) return;
        uint32_t i = it->second;
        uint32_t last = active.back();
        swap(active[i], active.back());
        pos_in_active[last] = i;
        active.pop_back();
        pos_in_active.erase(it);
    };

    vector<vector<uint32_t>> snapshots;
    snapshots.reserve(component.size());
    vector<pair<uint32_t, uint32_t>> end_tasks;
    end_tasks.reserve(component.size());

    for (const auto& e : events) {
        if (e.is_start) {
            add_active(e.b);
        } else {
            snapshots.emplace_back(active.begin(), active.end());
            end_tasks.emplace_back(e.pos, e.b);
            remove_active(e.b);
        }
    }

    auto check_intersection_with_ending_block = [&](uint32_t block, uint32_t ending_block) {
        double genetic_overlap = min(blocks[block].genetic_end, blocks[ending_block].genetic_end) - 
                               max(blocks[block].genetic_start, blocks[ending_block].genetic_start);
        if (genetic_overlap < min_genetic_length) return false;
        
        Roaring intersection = blocks[block].haplotypes_roaring & blocks[ending_block].haplotypes_roaring;
        if (intersection.cardinality() < 1) return false;
        
        return true;
    };

    struct ThreadBest {
        size_t size = 0;
        vector<uint32_t> clique;
    };
    
    int max_threads = omp_get_max_threads();
    vector<ThreadBest> best_per_thread(max_threads);

    #pragma omp parallel for schedule(guided)
    for (int ti = 0; ti < (int)end_tasks.size(); ++ti) {
        const auto& task = end_tasks[ti];
        const uint32_t end_pos = task.first;
        const uint32_t end_block = task.second;
        const auto& active_list = snapshots[ti];

        vector<uint32_t> cand_blocks;
        cand_blocks.reserve(active_list.size());
        vector<pair<uint32_t, uint32_t>> flat_intervals;
        flat_intervals.reserve(active_list.size() * 4);
        vector<uint32_t> offset;
        offset.reserve(active_list.size() + 1);
        offset.push_back(0);

        const auto end_ranks = blocks[end_block].get_haplotype_ranks(end_pos);
        const pair<uint32_t, uint32_t> ending_interval = make_pair(end_ranks.first, end_ranks.second);

        cand_blocks.push_back(end_block);
        flat_intervals.push_back(ending_interval);
        offset.push_back((uint32_t)flat_intervals.size());

        for (uint32_t b : active_list) {
            if (b == end_block) continue;
            if (!any_con[end_block].count(b) && !any_con[b].count(end_block)) continue;

            if (!check_intersection_with_ending_block(b, end_block)) continue;

            auto ival_list = find_allowable_intervals(blocks[b].site_end, end_pos, blocks[b],
                                                      0, (uint32_t)blocks[b].haplotypes.size() - 1);
            if (!ival_list.empty()) {
                cand_blocks.push_back(b);
                for (auto &iv : ival_list) {
                    flat_intervals.emplace_back(iv.first, iv.second);
                }
                offset.push_back((uint32_t)flat_intervals.size());
            }
        }

        if (cand_blocks.empty()) continue;

        struct PEv { uint32_t x; uint32_t local_id; bool start; };
        vector<PEv> pev;
        pev.reserve(flat_intervals.size() * 2);

        unordered_map<uint32_t, uint32_t> to_local;
        to_local.reserve(cand_blocks.size() * 2);
        make_local_index(cand_blocks, to_local);

        for (uint32_t li = 0; li < (uint32_t)cand_blocks.size(); ++li) {
            for (uint32_t p = offset[li]; p < offset[li + 1]; ++p) {
                const auto& iv = flat_intervals[p];
                pev.push_back({iv.first, li, true});
                pev.push_back({iv.second, li, false});
            }
        }

        sort(pev.begin(), pev.end(), [](const PEv& a, const PEv& b){
            if (a.x != b.x) return a.x < b.x;
            if (a.start != b.start) return a.start;
            return a.local_id < b.local_id;
        });

        vector<uint32_t> freq(cand_blocks.size(), 0);
        vector<uint32_t> active_blocks_local;
        active_blocks_local.reserve(cand_blocks.size());
        vector<int32_t> pos_in_vec(cand_blocks.size(), -1);

        size_t best_here = 0;
        vector<uint32_t> clique_here;

        for (const auto& e : pev) {
            if (!e.start) {
                if (active_blocks_local.size() > best_here) {
                    vector<uint32_t> current_clique;
                    current_clique.reserve(active_blocks_local.size());
                    for (uint32_t lid : active_blocks_local) {
                        current_clique.push_back(cand_blocks[lid]);
                    }
                    best_here = active_blocks_local.size();
                    clique_here = current_clique;
                }
                
                if (--freq[e.local_id] == 0) {
                    int i = pos_in_vec[e.local_id];
                    if (i >= 0) {
                        uint32_t last = active_blocks_local.back();
                        swap(active_blocks_local[i], active_blocks_local.back());
                        pos_in_vec[last] = i;
                        active_blocks_local.pop_back();
                        pos_in_vec[e.local_id] = -1;
                    }
                }
            } else {
                if (freq[e.local_id]++ == 0) {
                    pos_in_vec[e.local_id] = (int)active_blocks_local.size();
                    active_blocks_local.push_back(e.local_id);
                }
            }
        }

        int tid = omp_get_thread_num();
        if (best_here > best_per_thread[tid].size) {
            best_per_thread[tid].size = best_here;
            best_per_thread[tid].clique = move(clique_here);
        }
    }

    size_t global_best = 0;
    vector<uint32_t> max_clique;
    
    for (const auto& tb : best_per_thread) {
        if (tb.size > global_best) {
            global_best = tb.size;
            max_clique = tb.clique;
        }
    }
    
    return make_pair(max_clique, vector<uint32_t>());
}


struct VectorHash {
    size_t operator()(const vector<uint32_t>& vec) const {
        size_t seed = vec.size();
        for (uint32_t i : vec) {
            seed ^= i + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        }
        return seed;
    }
};

struct VectorEqual {
    bool operator()(const vector<uint32_t>& lhs, const vector<uint32_t>& rhs) const {
        return lhs == rhs;
    }
};

struct IntervalCache {
    unordered_map<uint64_t, vector<pair<uint32_t, uint32_t>>> cache;

    uint64_t get_key(int k, int T, uint32_t block_id) const {
        return (static_cast<uint64_t>(k) << 32) | (static_cast<uint64_t>(T) << 16) | block_id;
    }

    bool has(int k, int T, uint32_t block_id) const {
        return cache.find(get_key(k, T, block_id)) != cache.end();
    }

    vector<pair<uint32_t, uint32_t>> get(int k, int T, uint32_t block_id) const {
        auto it = cache.find(get_key(k, T, block_id));
        return it != cache.end() ? it->second : vector<pair<uint32_t, uint32_t>>();
    }

    void set(int k, int T, uint32_t block_id, const vector<pair<uint32_t, uint32_t>>& intervals) {
        cache[get_key(k, T, block_id)] = intervals;
    }
};

struct YEvent {
    uint32_t rank;
    bool is_start;
    uint32_t block_id;

    bool operator<(const YEvent& other) const {
        if (rank != other.rank) return rank < other.rank;
        return is_start && !other.is_start;
    }
};

struct XEvent {
    uint32_t position;
    bool is_start;
    uint32_t block_id;

    bool operator<(const XEvent& other) const {
        if (position != other.position) return position < other.position;
        return !is_start && other.is_start;
    }
};

class PositionAwareMaximalCliqueStore {
private:
    struct CliqueWithMaxEnd {
        vector<uint32_t> sorted_clique;
        uint32_t max_site_end;
        bool is_active;
    };

    vector<CliqueWithMaxEnd> all_cliques;
    const vector<Block>& blocks;
    vector<uint32_t> reusable_candidate_vec;

public:
    PositionAwareMaximalCliqueStore(const vector<Block>& blocks_ref) : blocks(blocks_ref) {
        all_cliques.reserve(1000000);
        reusable_candidate_vec.reserve(10000);
    }

    bool is_contained_in_existing(const vector<uint32_t>& candidate, uint32_t current_position) {
        if (all_cliques.empty()) return false;
        if (candidate.empty()) return true;

        reusable_candidate_vec.assign(candidate.begin(), candidate.end());
        sort(reusable_candidate_vec.begin(), reusable_candidate_vec.end());
        size_t candidate_size = reusable_candidate_vec.size();

        for (const auto& clique_data : all_cliques) {
            if (!clique_data.is_active) continue;

            const auto& global_vec = clique_data.sorted_clique;
            if (candidate_size > global_vec.size()) continue;

            if (!global_vec.empty()) {
                if (reusable_candidate_vec.front() < global_vec.front()) continue;
                if (reusable_candidate_vec.back() > global_vec.back()) continue;
            }

            if (is_subset_merge(reusable_candidate_vec, global_vec)) {
                return true;
            }
        }
        return false;
    }

    void add_maximal_clique(const unordered_set<uint32_t>& clique) {
        vector<uint32_t> clique_vec(clique.begin(), clique.end());
        sort(clique_vec.begin(), clique_vec.end());

        uint32_t max_site_end = 0;
        for (uint32_t block_id : clique) {
            max_site_end = max(max_site_end, blocks[block_id].site_end);
        }

        all_cliques.push_back({move(clique_vec), max_site_end, true});
    }

    void update_active_cliques(uint32_t current_position) {
        for (auto& clique_data : all_cliques) {
            if (clique_data.is_active && current_position > clique_data.max_site_end) {
                clique_data.is_active = false;
            }
        }
    }

    size_t size() const {
        return all_cliques.size();
    }

    size_t active_size() const {
        size_t count = 0;
        for (const auto& clique : all_cliques) {
            if (clique.is_active) count++;
        }
        return count;
    }

    vector<unordered_set<uint32_t>> get_cliques() const {
        vector<unordered_set<uint32_t>> result;
        result.reserve(all_cliques.size());
        for (const auto& clique_data : all_cliques) {
            result.push_back(unordered_set<uint32_t>(clique_data.sorted_clique.begin(), clique_data.sorted_clique.end()));
        }
        return result;
    }

private:
    bool is_subset_merge(const vector<uint32_t>& candidate, const vector<uint32_t>& global) {
        size_t i = 0, j = 0;
        while (i < candidate.size() && j < global.size()) {
            if (candidate[i] == global[j]) {
                i++; j++;
            } else if (candidate[i] < global[j]) {
                return false;
            } else {
                j++;
            }
        }
        return (i == candidate.size());
    }
};

vector<pair<uint32_t, uint32_t>> find_allowable_intervals_iterative(int k, int T, const Block& block, IntervalCache& interval_cache) {
    if (interval_cache.has(k, T, block.int_id)) {
        return interval_cache.get(k, T, block.int_id);
    }

    if (block.haplotypes.empty()) {
        interval_cache.set(k, T, block.int_id, {});
        return {};
    }

    vector<pair<uint32_t, uint32_t>> result;
    vector<pair<size_t, size_t>> stack;
    stack.push_back({0, block.haplotypes.size() - 1});

    while (!stack.empty()) {
        auto [start_idx, end_idx] = stack.back();
        stack.pop_back();

        if (start_idx > end_idx) continue;

        uint32_t first_hap = block.haplotypes[start_idx];
        uint32_t last_hap = block.haplotypes[end_idx];

        uint32_t first_k = get_rank(k, first_hap);
        uint32_t last_k = get_rank(k, last_hap);
        uint32_t first_kT = get_rank(T, first_hap);
        uint32_t last_kT = get_rank(T, last_hap);

        uint32_t len_k = last_k - first_k;
        uint32_t len_kT = last_kT - first_kT;

        if (len_k == len_kT) {
            result.push_back(make_pair(first_kT, last_kT));
        } else {
            size_t mid_idx = start_idx + (end_idx - start_idx) / 2;
            stack.push_back({mid_idx + 1, end_idx});
            stack.push_back({start_idx, mid_idx});
        }
    }

    if (result.size() > 1) {
        sort(result.begin(), result.end());
        vector<pair<uint32_t, uint32_t>> merged;
        merged.push_back(result[0]);

        for (size_t i = 1; i < result.size(); ++i) {
            if (result[i].first <= merged.back().second + 1) {
                merged.back().second = max(merged.back().second, result[i].second);
            } else {
                merged.push_back(result[i]);
            }
        }
        result = merged;
    }

    interval_cache.set(k, T, block.int_id, result);
    return result;
}

// Global reusable buffers to avoid allocations
vector<pair<uint32_t, uint32_t>> intervals_buffer_reusable;
vector<vector<uint32_t>> candidates_reusable;
vector<uint32_t> temp_candidate_reusable;

vector<vector<uint32_t>> find_maximal_cliques_optimized(const vector<Block>& blocks, double min_genetic_length = 0.0) {
  PositionAwareMaximalCliqueStore clique_store(blocks);
  IntervalCache interval_cache;
  int ev_counter = 0;
  
  // Pre-allocate global buffers
  intervals_buffer_reusable.reserve(1000000);
  candidates_reusable.reserve(1000000);
  temp_candidate_reusable.reserve(1000000);
  
  // Create events for x-axis sweep with pre-allocation
  vector<XEvent> x_events;
  x_events.reserve(blocks.size() * 2);
  for (uint32_t i = 0; i < blocks.size(); ++i) {
    x_events.push_back({blocks[i].site_start, true, i});
    x_events.push_back({blocks[i].site_end, false, i});
  }
  
  sort(x_events.begin(), x_events.end());
  
  //  X-axis sweep - maintain active set of blocks with pre-allocation
  unordered_set<uint32_t> active_set;
  active_set.reserve(blocks.size());
  
  for (const XEvent& event : x_events) {
    ev_counter++;
    /**if ((ev_counter-1) % 100 == 0 && ev_counter > 1) {
      cout << ev_counter << " events processed... Cliques found: " << clique_store.size()
           << " (Active: " << clique_store.active_size() << ")\n";
    }
     **/
    
    if (event.is_start) {
      active_set.insert(event.block_id);
    } else {
      if (active_set.empty()) continue;
      
      const Block& ending_block = blocks[event.block_id];
      uint32_t current_position = event.position;
      
      // Update which cliques are still active for containment checks
      clique_store.update_active_cliques(current_position);
      
      // Y-axis sweep - process rank intervals using reusable buffer
      vector<YEvent> y_events;
      y_events.reserve(active_set.size() * 500000); 
      
      for (uint32_t block_id : active_set) {
        const Block& block = blocks[block_id];
        
        double genetic_overlap = min(block.genetic_end, ending_block.genetic_end) -
          max(block.genetic_start, ending_block.genetic_start);
        if (genetic_overlap < min_genetic_length) continue;
        
        // Use optimized iterative version with caching
        auto intervals = find_allowable_intervals_iterative(block.site_end, current_position, block, interval_cache);
        
        for (const auto& interval : intervals) {
          y_events.push_back({interval.first, true, block_id});
          y_events.push_back({interval.second, false, block_id});
        }
      }
      
      if (y_events.empty()) {
        active_set.erase(event.block_id);
        continue;
      }
      
      sort(y_events.begin(), y_events.end());
      
      // Y-axis sweep - collect candidate cliques for this end position
      unordered_map<uint32_t, int> active_count;
      active_count.reserve(y_events.size() / 2);
      unordered_set<uint32_t> y_active_set;
      y_active_set.reserve(y_events.size() / 2);
      
      candidates_reusable.clear();
      unordered_set<vector<uint32_t>, VectorHash, VectorEqual> current_candidates;
      
      for (const YEvent& y_event : y_events) {
        if (y_event.is_start) {
          active_count[y_event.block_id]++;
          y_active_set.insert(y_event.block_id);
        } else {
          if (y_active_set.size() >= 2) {
            // Convert to sorted vector using reusable buffer and store as candidate
            temp_candidate_reusable.assign(y_active_set.begin(), y_active_set.end());
            sort(temp_candidate_reusable.begin(), temp_candidate_reusable.end());
            current_candidates.insert(temp_candidate_reusable);
          }
          
          active_count[y_event.block_id]--;
          if (active_count[y_event.block_id] == 0) {
            y_active_set.erase(y_event.block_id);
          }
        }
      }
      
      // Process candidates from this end position against global maximal cliques
      // Convert candidates to vector and sort by size (largest first)
      candidates_reusable.assign(current_candidates.begin(), current_candidates.end());
      sort(candidates_reusable.begin(), candidates_reusable.end(),
           [](const vector<uint32_t>& a, const vector<uint32_t>& b) {
             return a.size() > b.size(); // Sort descending by size
           });
      
      for (const auto& candidate_vec : candidates_reusable) {
        // Check if candidate is contained in any existing maximal clique
        // Uses POSITION-AWARE checking - only active cliques are checked
        if (!clique_store.is_contained_in_existing(candidate_vec, current_position)) {
          unordered_set<uint32_t> candidate_set(candidate_vec.begin(), candidate_vec.end());
          clique_store.add_maximal_clique(candidate_set);
        }
      }
      active_set.erase(event.block_id);
    }
  }
  
  // Convert back to sorted vectors for output - ALL cliques are returned
  vector<vector<uint32_t>> maximal_cliques;
  auto clique_sets = clique_store.get_cliques();
  maximal_cliques.reserve(clique_sets.size());
  for (const auto& clique_set : clique_sets) {
    vector<uint32_t> clique_vec(clique_set.begin(), clique_set.end());
    sort(clique_vec.begin(), clique_vec.end());
    maximal_cliques.push_back(clique_vec);
  }
  
  return maximal_cliques;
}

void write_maximal_cliques(const vector<vector<uint32_t>>& maximal_cliques,
                          const vector<Block>& blocks,
                          const string& output_filepath) {
    ofstream outfile(output_filepath);
    
    outfile << "clique_id\tclique_size\tsite_start\tsite_end\t"
            << "phys_start\tphys_end\tgenetic_start\tgenetic_end\t"
            << "blocks_info\n";
    
    for (size_t i = 0; i < maximal_cliques.size(); ++i) {
        const auto& clique = maximal_cliques[i];
        
        uint32_t site_start = numeric_limits<uint32_t>::max();
        uint32_t site_end = 0;
        uint32_t phys_start = numeric_limits<uint32_t>::max();
        uint32_t phys_end = 0;
        double genetic_start = numeric_limits<double>::max();
        double genetic_end = 0.0;
        
        for (uint32_t block_id : clique) {
            const Block& block = blocks[block_id];
            site_start = min(site_start, block.site_start);
            site_end = max(site_end, block.site_end);
            phys_start = min(phys_start, block.phys_start);
            phys_end = max(phys_end, block.phys_end);
            genetic_start = min(genetic_start, block.genetic_start);
            genetic_end = max(genetic_end, block.genetic_end);
        }
        
        stringstream blocks_info;
        blocks_info << "(";
        for (size_t j = 0; j < clique.size(); ++j) {
            uint32_t block_id = clique[j];
            const Block& block = blocks[block_id];
            blocks_info << block.id << ":" 
                       << block.site_start << "-" << block.site_end << ":"
                       << block.phys_start << "-" << block.phys_end << ":"
                       << block.genetic_start << "-" << block.genetic_end << ":"
                       << block.haplotypes.size() << "haps";
            if (j < clique.size() - 1) {
                blocks_info << "; ";
            }
        }
        blocks_info << ")";
        
        outfile << "clique_" << i + 1 << "\t"
                << clique.size() << "\t"
                << site_start << "\t" << site_end << "\t"
                << phys_start << "\t" << phys_end << "\t"
                << genetic_start << "\t" << genetic_end << "\t"
                << blocks_info.str() << "\n";
    }
    
    outfile.close();
}


unordered_map<string, string> parse_arguments(int argc, char* argv[]) {
    unordered_map<string, string> args;
    
    for (int i = 1; i < argc; i += 2) {
        if (i + 1 < argc) {
            string key = argv[i];
            if (key[0] == '-') {
                args[key] = argv[i + 1];
            }
        }
    }
    
    return args;
}

unsigned int get_available_cpus() {
    return thread::hardware_concurrency();
}

void run_mc_mode(const std::vector<std::string>& args) {
    unordered_map<string, string> arg_map;
    for (size_t i = 0; i < args.size(); i += 2) {
        if (i + 1 < args.size()) {
            arg_map[args[i]] = args[i + 1];
        }
    }

    string vcf_filepath = arg_map["--vcf"];
    string block_filepath = arg_map["--blocks"];
    string rank_bin_filepath = arg_map["--ranks"];
    string output_prefix = arg_map.count("--output") ? arg_map["--output"] : "output";
    uint32_t min_shared = arg_map.count("--w-cc") ? stoul(arg_map["--w-cc"]) : 2;
    string length_metric = arg_map.count("--lm") ? arg_map["--lm"] : "s";
    string l_cc_str = arg_map.count("--l-cc") ? arg_map["--l-cc"] : "1";
    unsigned int num_threads = arg_map.count("--threads") ? stoul(arg_map["--threads"]) : get_available_cpus();
    double min_genetic_length = arg_map.count("--length") ? stod(arg_map["--length"]) : 1.0;

    uint8_t constraints = 0;
    uint32_t min_site = 1;
    uint32_t min_phys = 1000;
    double min_genetic = 0.001;

    if (length_metric == "s") {
        constraints = SITE_OVERLAP;
        min_site = stoul(l_cc_str);
    } else if (length_metric == "p") {
        constraints = PHYSICAL_OVERLAP;
        min_phys = stoul(l_cc_str);
    } else if (length_metric == "g") {
        constraints = GENETIC_OVERLAP;
        min_genetic = stod(l_cc_str);
    } else if (length_metric == "a") {
        constraints = ALL_OVERLAP;
        istringstream iss(l_cc_str);
        string token;
        if (getline(iss, token, ' ')) min_site = stoul(token);
        if (getline(iss, token, ' ')) min_phys = stoul(token);
        if (getline(iss, token, ' ')) min_genetic = stod(token);
    } else if (length_metric == "o") {
        constraints = ANY_OVERLAP;
        istringstream iss(l_cc_str);
        string token;
        if (getline(iss, token, ' ')) min_site = stoul(token);
        if (getline(iss, token, ' ')) min_phys = stoul(token);
        if (getline(iss, token, ' ')) min_genetic = stod(token);
    } else {
        cerr << "Error: Invalid length metric. Use s, p, g, a, or o.\n";
        return;
    }

    omp_set_num_threads(num_threads);

    size_t site_count = 0;
    vector<string> samples = read_vcf_samples(vcf_filepath, site_count);
    M = samples.size() * 2;
    N = site_count;
    
    unordered_map<string, uint32_t> haplotype_map = create_haplotype_map(samples);
    vector<Block> blocks = read_blocks_mapped(block_filepath, haplotype_map);

    read_ranks_from_binary(rank_bin_filepath, N, M);

    auto components = find_connected_components(blocks, min_shared, constraints,
                                              min_site, min_phys, min_genetic);

    ofstream outfile_degrees(output_prefix + "-cc-degrees.txt");
    for (size_t t = 0; t < blocks.size(); t++) {
        outfile_degrees << t << "\t" << blocks[t].degree << "\n";
    }
    outfile_degrees.close();

    vector<unordered_set<uint32_t>> any_con = get_adjancey_list(blocks);

    vector<vector<uint32_t>> max_cliques(components.size());

    #pragma omp parallel for schedule(dynamic)
    for (uint32_t i = 0; i < components.size(); ++i) {
        auto result = find_max_clique(blocks, components[i], any_con, min_genetic_length);
        max_cliques[i] = result.first;
    }

    ofstream outfile(output_prefix + "-cc-maxCliques.txt");
    
    for (size_t i = 0; i < components.size(); ++i) {
        outfile << "\nComponent " << i + 1 << " (" << components[i].size() << " blocks)\n";
        outfile << "Max clique size: " << max_cliques[i].size() << "\n";
        
        if (!max_cliques[i].empty()) {
            double max_genetic_start = blocks[max_cliques[i][0]].genetic_start;
            double min_genetic_end = blocks[max_cliques[i][0]].genetic_end;
            Roaring haplotype_intersection = blocks[max_cliques[i][0]].haplotypes_roaring;
            
            for (size_t j = 1; j < max_cliques[i].size(); ++j) {
                max_genetic_start = max(max_genetic_start, blocks[max_cliques[i][j]].genetic_start);
                min_genetic_end = min(min_genetic_end, blocks[max_cliques[i][j]].genetic_end);
                haplotype_intersection &= blocks[max_cliques[i][j]].haplotypes_roaring;
            }
            
            double genetic_length = max(0.0, min_genetic_end - max_genetic_start);
            size_t haplotype_width = haplotype_intersection.cardinality();
            
            outfile << "Genetic length: " << genetic_length << " cM, Haplotype width: " << haplotype_width << "\n";
            
            for (auto idx : max_cliques[i]) {
                outfile << "  " << blocks[idx].id
                        << " (sites " << blocks[idx].site_start << "-" << blocks[idx].site_end
                        << ", phys " << blocks[idx].phys_start << "-" << blocks[idx].phys_end
                        << ", genetic " << blocks[idx].genetic_start << "-" << blocks[idx].genetic_end << ")\n";
            }
        }
    }
    
    outfile.close();
}

void run_lc_mode(const std::vector<std::string>& args) {
    unordered_map<string, string> arg_map;
    for (size_t i = 0; i < args.size(); i += 2) {
        if (i + 1 < args.size()) {
            arg_map[args[i]] = args[i + 1];
        }
    }

    string block_filepath = arg_map["--blocks"];
    string vcf_filepath = arg_map["--vcf"];
    string rank_bin_filepath = arg_map["--ranks"];
    string output_filepath = arg_map["--output"];
    double min_genetic_length = arg_map.count("--length") ? stod(arg_map["--length"]) : 1.5;

    size_t site_count = 0;
    vector<string> samples = read_vcf_samples(vcf_filepath, site_count);
    size_t num_haplotypes = samples.size() * 2;
    
    auto haplotype_map = create_haplotype_map(samples);
    vector<Block> blocks = read_blocks_mapped(block_filepath, haplotype_map);

    read_ranks_from_binary(rank_bin_filepath, site_count, num_haplotypes);

    cout << "Finding maximal cliques ...\n";
    cout << "Minimum genetic length: " << min_genetic_length << " cM\n";

    auto maximal_cliques = find_maximal_cliques_optimized(blocks, min_genetic_length);
    
    write_maximal_cliques(maximal_cliques, blocks, output_filepath);
}

void print_usage() {
    cout << "Usage: SLAB <mode> [options]\n";
    cout << "Modes:\n";
    cout << "  mc - Find maximum cliques in connected components\n";
    cout << "  lc - Find local cores (maximal cliques)\n\n";
    
    cout << "MC Mode Options:\n";
    cout << "  --vcf <file>        Input VCF file path\n";
    cout << "  --blocks <file>     File path to block files\n";
    cout << "  --ranks <file>      Path to the PPA matrix in binary format\n";
    cout << "  --w-cc <int>        Minimum haplotype shared for connected component (default: 2)\n";
    cout << "  --lm <s|p|g|a|o>    Length cut-off metric (s=sites, p=physical, g=genetic, a=all, o=one) (default: s)\n";
    cout << "  --l-cc <value>      Minimum length for connected component (default: 1)\n";
    cout << "                      For s/p: integer, for g: double, for a/o: \"min_site min_phys min_genetic\"\n";
    cout << "  --length <double>   Minimum genetic length (default: 1.0)\n";
    cout << "  --threads <int>     Number of threads (default: available CPUs)\n";
    cout << "  --output <prefix>   Output file prefix (default: output)\n\n";
    
    cout << "LC Mode Options:\n";
    cout << "  --vcf <file>        Input VCF file path\n";
    cout << "  --blocks <file>     File path to block files\n";
    cout << "  --ranks <file>      Path to the PPA matrix in binary format\n";
    cout << "  --output <file>     Output file path\n";
    cout << "  --length <double>   Minimum genetic length (default: 1.5)\n";
}
