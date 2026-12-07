#ifndef _BNB_SOLVER_H_
#define _BNB_SOLVER_H_

#include "Utility.h"
#include "Timer.h"
#include "new_kDN.h"

#include <cstdint>
#include <limits>

struct BnbOptions {
    enum BranchRule {
        MIN_KDEGREE,
        REDUCTION_AWARE
    };

    bool forced_closure = false;
    bool conflict_bound = false;
    BranchRule branch_rule = MIN_KDEGREE;
    ui conflict_gap_threshold = 64;
    std::uint64_t conflict_scan_budget = 200000;
    ui branch_sample_size = 16;
};

struct BnbStats {
    std::uint64_t nodes = 0;
    std::uint64_t include_branches = 0;
    std::uint64_t exclude_branches = 0;

    std::uint64_t closure_calls = 0;
    std::uint64_t closure_rounds = 0;
    std::uint64_t forced_distance_deletions = 0;
    std::uint64_t neighborhood_size_deletions = 0;
    std::uint64_t forced_incompatibility_prunes = 0;
    std::uint64_t closure_early_bound_prunes = 0;
    std::uint64_t closure_avoided_deletions = 0;

    std::uint64_t matching_calls = 0;
    std::uint64_t matching_prunes = 0;
    std::uint64_t matching_edges = 0;
    std::uint64_t matching_max_edges = 0;
    std::uint64_t matching_gap_skips = 0;
    std::uint64_t matching_budget_stops = 0;
    std::uint64_t matching_time_us = 0;

    std::uint64_t branch_score_calls = 0;
    std::uint64_t branch_candidates_evaluated = 0;
    std::uint64_t branch_different_from_baseline = 0;
    std::uint64_t branch_gin_sum = 0;
    std::uint64_t branch_gout_sum = 0;
    ui branch_gin_max = 0;
    ui branch_gout_max = 0;

    void merge(const BnbStats &other) {
        nodes += other.nodes;
        include_branches += other.include_branches;
        exclude_branches += other.exclude_branches;
        closure_calls += other.closure_calls;
        closure_rounds += other.closure_rounds;
        forced_distance_deletions += other.forced_distance_deletions;
        neighborhood_size_deletions += other.neighborhood_size_deletions;
        forced_incompatibility_prunes += other.forced_incompatibility_prunes;
        closure_early_bound_prunes += other.closure_early_bound_prunes;
        closure_avoided_deletions += other.closure_avoided_deletions;
        matching_calls += other.matching_calls;
        matching_prunes += other.matching_prunes;
        matching_edges += other.matching_edges;
        matching_max_edges = std::max(matching_max_edges, other.matching_max_edges);
        matching_gap_skips += other.matching_gap_skips;
        matching_budget_stops += other.matching_budget_stops;
        matching_time_us += other.matching_time_us;
        branch_score_calls += other.branch_score_calls;
        branch_candidates_evaluated += other.branch_candidates_evaluated;
        branch_different_from_baseline += other.branch_different_from_baseline;
        branch_gin_sum += other.branch_gin_sum;
        branch_gout_sum += other.branch_gout_sum;
        branch_gin_max = std::max(branch_gin_max, other.branch_gin_max);
        branch_gout_max = std::max(branch_gout_max, other.branch_gout_max);
    }
};

class BnbSolver {
public:
    ui n;
    ui K;
    kDN *kdn = nullptr;
    ui *SR = nullptr;
    ui *SR_rid = nullptr;
    ui *Qv = nullptr;
    bool *is_in_q = nullptr;
    ui quecnt = 0;
    Timer timer;
    ui *best_solution = nullptr;
    ui best_solution_size = 0;
    double time_limit_s = 600.0;
    bool time_out = false;
    const ui *ids = nullptr;
    BnbOptions options;
    BnbStats stats;
    vector<char> matching_used;
    ui closure_pending_count = 0;
    vector<pair<ui, ui> > branch_sample;
    vector<ui> critical_vertices;

    void release_memory() {
        delete kdn;
        kdn = nullptr;
        delete[] SR;
        SR = nullptr;
        delete[] SR_rid;
        SR_rid = nullptr;
        delete[] Qv;
        Qv = nullptr;
        delete[] best_solution;
        best_solution = nullptr;
        delete[] is_in_q;
        is_in_q = nullptr;
    }

    BnbSolver(ui _n, ui _k, const vector<pair<ui, ui>> &edges_list,
            double time_limit_seconds = 600.0,
            const BnbOptions &_options = BnbOptions()) {
        time_limit_s = time_limit_seconds;
        n = _n;
        K = _k;
        options = _options;
        if(check_time()) return;
        try {
        kdn = new kDN(n, K, edges_list, &timer, time_limit_s, &time_out);
        if(check_time()) return;
        SR = new ui[n + 1];
        SR_rid = new ui[n + 1];
        Qv = new ui[n + 1];
        is_in_q = new bool[n + 1];
        best_solution = new ui[n + 1];
        if(options.conflict_bound) matching_used.assign(n, 0);
        if(options.branch_rule == BnbOptions::REDUCTION_AWARE) {
            branch_sample.reserve(std::min(n, options.branch_sample_size));
            critical_vertices.reserve(n);
        }
        } catch(...) {
            release_memory();
            throw;
        }
    }

    ~BnbSolver() {
        release_memory();
    }

    bool check_time() {
        publish_signal_best_size(best_solution_size);
        if(time_out) return true;
        if(stop_requested()) {
            time_out = true;
            if(kdn != nullptr) kdn->time_out = true;
            return true;
        }
        if(kdn != nullptr && kdn->time_out) {
            time_out = true;
            return true;
        }
        if(timer.elapsed() / 1000000.0 >= time_limit_s) {
            time_out = true;
            if(kdn != nullptr) kdn->time_out = true;
            return true;
        }
        return false;
    }

    void BB_search(ui S_end,ui R_end,ui level,bool choose_zero,
            bool fuse_certified_root_closure = false) {
        if(check_time()) return;
        stats.nodes++;
        if(R_end <= best_solution_size) return;
        if(fuse_certified_root_closure) {
            // Graph::pp supplies an induced K-ball rooted at SR[0], so all
            // root-to-candidate distances are already certified.  Fuse the
            // remaining first closure round (the neighborhood-size test) with
            // BB_search's mandatory minimum-degree scan below.
            stats.closure_calls++;
            stats.closure_rounds++;
            closure_pending_count = 0;
        }
        ui u = n;
        ui min_kn = n;
        ui min_kn2 = n;
        for(ui i = 0;i < S_end;i ++) {
            if((i & 1023U) == 0 && check_time()) return;
            ui tmp = kdn->get_knb(SR[i], level);
            if(tmp < best_solution_size)return;
            if(tmp < min_kn2) {
                min_kn2 = kdn->get_knb(SR[i], level);
            }
        }

        for(ui i = S_end;i < R_end;i ++) {
            if(((i - S_end) & 1023U) == 0 && check_time()) return;
            const ui current_kn = kdn->get_knb(SR[i], level);
            if(fuse_certified_root_closure
                    && current_kn < best_solution_size) {
                const ui v = SR[i];
                Qv[closure_pending_count++] = v;
                is_in_q[v] = false;
                if(closure_pending_exhausts_bound(R_end)) return;
            }
            if(min_kn > current_kn) {
                min_kn = current_kn;
                u = SR[i];
            }
        }
        if(fuse_certified_root_closure && closure_pending_count != 0) {
            if(!materialize_closure_pending(S_end, R_end, level)) return;
            if(!forced_neighborhood_closure_impl(
                    S_end, R_end, level, false, false)) return;
            BB_search(S_end, R_end, level, choose_zero, false);
            return;
        }
        min_kn = min(min_kn, min_kn2);
        if(min_kn == R_end - 1){
            best_solution_size = R_end;
            for(ui i = 0;i < R_end;i ++) {
                best_solution[i] = SR[i];
            }
            return;
        }
        if(S_end == R_end) return;
        if(conflict_matching_prunes(S_end, R_end, level)) return;
        if(check_time()) return;
        if(options.branch_rule == BnbOptions::REDUCTION_AWARE) {
            u = choose_reduction_aware_vertex(S_end, R_end, level, u);
            if(check_time()) return;
        }
        ui old_R_end = R_end;
        const ui parent_closed_bound = best_solution_size;
        if(choose_zero) {
            assert(S_end == 0);
            u = SR[0];
        }
        if(u == n){
            cout << "error: u == n" << endl;
            return;
        }
        if(choose_zero) {
            S_end++;
            stats.include_branches++;
            if(move_u_to_S_and_prune(S_end, R_end, level,
                    true, parent_closed_bound)) {
                if(time_out) return;
                BB_search(S_end, R_end, level + 1, 0);
            }
            if(time_out) return;
            restore_SR(S_end, R_end, level, old_R_end);
            S_end--;
            return;
        }
        assert(SR_rid[u] < R_end);
        swap_SR(S_end, SR_rid[u]);
        
        stats.exclude_branches++;
        if(Remove_u_and_prune(S_end, R_end, level)) {
            if(time_out) return;
            BB_search(S_end, R_end, level + 1, 0);
        }
        if(time_out) return;
        restore_SR(S_end, R_end, level, old_R_end);
        swap_SR(S_end, SR_rid[u]);
        S_end++;
        stats.include_branches++;
        if(move_u_to_S_and_prune(S_end, R_end, level,
                true, parent_closed_bound)) {
            if(time_out) return;
            BB_search(S_end, R_end, level + 1, 0);
        }
        if(time_out) return;
        restore_SR(S_end, R_end, level, old_R_end);
        S_end--;
        return;
    }

    ui choose_reduction_aware_vertex(ui S_end, ui R_end, ui level,
            ui baseline_vertex) {
        stats.branch_score_calls++;
        const ui sample_limit = std::min(options.branch_sample_size,
                R_end - S_end);
        if(sample_limit == 0) return baseline_vertex;

        branch_sample.clear();
        for(ui i = S_end; i < R_end; ++i) {
            if(((i - S_end) & 1023U) == 0 && check_time()) {
                return baseline_vertex;
            }
            const ui v = SR[i];
            const pair<ui, ui> candidate(kdn->get_knb(v, level), v);
            vector<pair<ui, ui> >::iterator position = std::lower_bound(
                    branch_sample.begin(), branch_sample.end(), candidate);
            if(branch_sample.size() == sample_limit
                    && position == branch_sample.end()) {
                continue;
            }
            branch_sample.insert(position, candidate);
            if(branch_sample.size() > sample_limit) branch_sample.pop_back();
        }

        critical_vertices.clear();
        for(ui i = S_end; i < R_end; ++i) {
            if(((i - S_end) & 1023U) == 0 && check_time()) {
                return baseline_vertex;
            }
            const ui x = SR[i];
            if(kdn->get_knb(x, level) == best_solution_size) {
                critical_vertices.push_back(x);
            }
        }

        ui best_vertex = baseline_vertex;
        ui best_degree = n;
        std::uint64_t best_score = 0;
        for(const pair<ui, ui> &entry : branch_sample) {
            if(check_time()) return baseline_vertex;
            const ui degree = entry.first;
            const ui v = entry.second;
            const ui g_in = R_end - degree - 1;
            ui g_out = 1;
            for(ui x : critical_vertices) {
                if(x != v && kdn->get_dist(x, v) != n + 1) ++g_out;
            }

            const std::uint64_t left = static_cast<std::uint64_t>(g_in) + 1ULL;
            const std::uint64_t right = static_cast<std::uint64_t>(g_out) + 1ULL;
            const std::uint64_t score = left != 0
                    && right > std::numeric_limits<std::uint64_t>::max() / left
                    ? std::numeric_limits<std::uint64_t>::max()
                    : left * right;

            stats.branch_candidates_evaluated++;
            stats.branch_gin_sum += g_in;
            stats.branch_gout_sum += g_out;
            stats.branch_gin_max = std::max(stats.branch_gin_max, g_in);
            stats.branch_gout_max = std::max(stats.branch_gout_max, g_out);
            if(score > best_score
                    || (score == best_score && degree < best_degree)
                    || (score == best_score && degree == best_degree
                        && v < best_vertex)) {
                best_score = score;
                best_degree = degree;
                best_vertex = v;
            }
        }
        if(best_vertex != baseline_vertex) {
            stats.branch_different_from_baseline++;
        }
        return best_vertex;
    }

    bool conflict_matching_prunes(ui S_end, ui R_end, ui level) {
        if(!options.conflict_bound) return false;
        const ui gap = R_end - best_solution_size;
        if(gap == 0) return true;
        if(gap > options.conflict_gap_threshold) {
            stats.matching_gap_skips++;
            return false;
        }

        stats.matching_calls++;
        Timer matching_timer;
        if(matching_used.size() != n) matching_used.assign(n, 0);
        else std::fill(matching_used.begin(), matching_used.end(), 0);
        ui matching_size = 0;
        std::uint64_t scanned_pairs = 0;
        bool budget_stopped = false;

        for(ui i = S_end; i < R_end && matching_size < gap; ++i) {
            if(((i - S_end) & 255U) == 0 && check_time()) break;
            const ui u = SR[i];
            if(matching_used[u]) continue;
            for(ui j = i + 1; j < R_end; ++j) {
                const ui v = SR[j];
                if(matching_used[v]) continue;
                if(options.conflict_scan_budget != 0
                        && scanned_pairs >= options.conflict_scan_budget) {
                    budget_stopped = true;
                    break;
                }
                ++scanned_pairs;
                if((scanned_pairs & 4095ULL) == 0 && check_time()) break;
                if(kdn->get_dist(u, v) != n + 1) continue;
                matching_used[u] = 1;
                matching_used[v] = 1;
                ++matching_size;
                break;
            }
            if(budget_stopped || time_out) break;
        }

        stats.matching_time_us +=
                static_cast<std::uint64_t>(matching_timer.elapsed());
        stats.matching_edges += matching_size;
        stats.matching_max_edges = std::max<std::uint64_t>(
                stats.matching_max_edges, matching_size);
        if(budget_stopped) stats.matching_budget_stops++;
        if(matching_size >= gap) {
            stats.matching_prunes++;
            return true;
        }
        return false;
    }

    bool closure_pending_exhausts_bound(ui R_end) {
        if(static_cast<size_t>(closure_pending_count)
                < static_cast<size_t>(R_end - best_solution_size)) {
            return false;
        }
        stats.closure_early_bound_prunes++;
        stats.closure_avoided_deletions += closure_pending_count;
        return true;
    }

    bool materialize_closure_pending(ui S_end, ui &R_end, ui level) {
        // Store vertex ids rather than SR positions.  Each swap moves the
        // deleted vertex into the rollback tail, whose forward traversal
        // restores vertices in reverse deletion order.
        for(ui i = 0; i < closure_pending_count; ++i) {
            if(check_time()) return false;
            const ui v = Qv[i];
            assert(SR_rid[v] >= S_end && SR_rid[v] < R_end);
            kdn->delete_vertex(v, level);
            if(check_time()) return false;
            swap_SR(--R_end, SR_rid[v]);
            if(is_in_q[v]) stats.forced_distance_deletions++;
            else stats.neighborhood_size_deletions++;
        }
        return true;
    }

    bool forced_neighborhood_closure_impl(ui S_end, ui &R_end, ui level,
            bool first_round_forced_distances_certified, bool count_call) {
        if(count_call) stats.closure_calls++;
        bool first_round = true;
        while(true) {
            if(check_time()) return false;
            if(R_end <= best_solution_size) return false;
            stats.closure_rounds++;

            for(ui i = 0; i < S_end; ++i) {
                if((i & 255U) == 0 && check_time()) return false;
                const ui s = SR[i];
                if(kdn->get_knb(s, level) < best_solution_size) {
                    return false;
                }
                for(ui j = i + 1; j < S_end; ++j) {
                    if(kdn->get_dist(s, SR[j]) == n + 1) {
                        stats.forced_incompatibility_prunes++;
                        return false;
                    }
                }
            }

            // Evaluate a whole round against one stable H[R].  A vertex that
            // is invalid in this snapshot remains invalid after other pending
            // vertices are deleted: distances cannot decrease and k-balls
            // cannot grow.  Keeping the round non-mutating also lets the size
            // bound prune before any expensive kDN update is materialized.
            closure_pending_count = 0;
            for(ui i = S_end; i < R_end; ++i) {
                if(((i - S_end) & 255U) == 0 && check_time()) return false;
                const ui v = SR[i];
                bool outside_forced_ball = false;
                if(!(first_round && first_round_forced_distances_certified)) {
                    for(ui j = 0; j < S_end; ++j) {
                        if(kdn->get_dist(SR[j], v) == n + 1) {
                            outside_forced_ball = true;
                            break;
                        }
                    }
                }

                bool delete_by_neighborhood = false;
                if(!outside_forced_ball) {
                    delete_by_neighborhood =
                            kdn->get_knb(v, level) < best_solution_size;
                }
                if(!outside_forced_ball && !delete_by_neighborhood) {
                    continue;
                }

                Qv[closure_pending_count++] = v;
                is_in_q[v] = outside_forced_ball;
                if(closure_pending_exhausts_bound(R_end)) return false;
            }

            if(closure_pending_count == 0) return true;
            if(!materialize_closure_pending(S_end, R_end, level)) return false;
            first_round = false;
            // Deletions can expose new forced conflicts or shrink additional
            // k-balls, so scan the new H[R] until a fixed point is reached.
        }
    }

    bool forced_neighborhood_closure(ui S_end, ui &R_end, ui level) {
        return forced_neighborhood_closure_impl(
                S_end, R_end, level, false, true);
    }

    bool Remove_u_and_prune(ui S_end,ui &R_end,ui level) {
        if(check_time()) return false;
        if(S_end == R_end) {
            return false;
        }
        if(options.forced_closure) {
            ui u = SR[S_end];
            kdn->delete_vertex(u, level);
            if(check_time()) return false;
            swap_SR(--R_end, SR_rid[u]);
            if(R_end <= best_solution_size) return false;
            return forced_neighborhood_closure(S_end, R_end, level);
        }
        quecnt = 0;
        memset(is_in_q, false, sizeof(bool) * n);
        Qv[quecnt++] = SR[S_end];
        is_in_q[SR[S_end]] = true;
        while(quecnt > 0){
            if(check_time()) return false;
            ui u = Qv[--quecnt];
            kdn->delete_vertex(u, level);
            if(check_time()) return false;
            swap_SR(--R_end, SR_rid[u]);
            is_in_q[u] = false;
            for(ui i = 0;i < R_end;i++){
                if((i & 1023U) == 0 && check_time()) return false;
                if(is_in_q[SR[i]] == true) continue;
                if(kdn->get_knb(SR[i], level) < best_solution_size){
                    if(i < S_end)return false;
                    Qv[quecnt++] = SR[i];
                    is_in_q[SR[i]] = true;
                    if(R_end - quecnt <= best_solution_size) {
                        return false;
                    }
                }
            }
        }
        if(R_end <= best_solution_size) {
            return false;
        }else{
            return true;
        }
    }

    void restore_SR(ui S_end,ui &R_end,ui level,ui old_R_end) {
        for(ui i = R_end;i < old_R_end;i++) {
            if(check_time()) return;
            ui u = SR[i];
            assert(SR_rid[u] == i);
            //cout << "add" << " " << u << ' '  << level << endl;
            kdn->add_vertex_in_order(u, level);
            if(check_time()) return;
            
        }
        R_end = old_R_end;
    }

    bool move_u_to_S_and_prune(ui S_end,ui &R_end,ui level,
            bool parent_was_closed = false, ui parent_closed_bound = 0){
        if(check_time()) return false;
        if(options.forced_closure) {
            if(!parent_was_closed) {
                return forced_neighborhood_closure_impl(
                        S_end, R_end, level, false, true);
            }

            // The parent is already closed.  Adding a forced vertex does not
            // change H[R], so only constraints involving that new vertex can
            // be newly violated.  If the exclude branch raised B, degrees
            // must also be rechecked against the stronger incumbent.
            stats.closure_calls++;
            stats.closure_rounds++;
            if(R_end <= best_solution_size) return false;
            const ui new_forced = SR[S_end - 1];
            const bool bound_changed =
                    parent_closed_bound != best_solution_size;

            if(kdn->get_knb(new_forced, level) < best_solution_size) {
                return false;
            }
            for(ui i = 0; i + 1 < S_end; ++i) {
                if((i & 255U) == 0 && check_time()) return false;
                const ui old_forced = SR[i];
                if(bound_changed
                        && kdn->get_knb(old_forced, level)
                            < best_solution_size) {
                    return false;
                }
                if(kdn->get_dist(old_forced, new_forced) == n + 1) {
                    stats.forced_incompatibility_prunes++;
                    return false;
                }
            }

            closure_pending_count = 0;
            for(ui i = S_end; i < R_end; ++i) {
                if(((i - S_end) & 255U) == 0 && check_time()) return false;
                const ui v = SR[i];
                const bool outside_new_forced_ball =
                        kdn->get_dist(new_forced, v) == n + 1;
                const bool delete_by_new_bound = bound_changed
                        && !outside_new_forced_ball
                        && kdn->get_knb(v, level) < best_solution_size;
                if(!outside_new_forced_ball && !delete_by_new_bound) continue;
                Qv[closure_pending_count++] = v;
                is_in_q[v] = outside_new_forced_ball;
                if(closure_pending_exhausts_bound(R_end)) return false;
            }

            if(closure_pending_count == 0) return true;
            if(!materialize_closure_pending(S_end, R_end, level)) return false;
            return forced_neighborhood_closure_impl(
                    S_end, R_end, level, false, false);
        }
        
        quecnt = 0;
        memset(is_in_q, false, sizeof(bool) * n);
        for(ui i = 0;i < S_end - 1;i++){
            if((i & 1023U) == 0 && check_time()) return false;
            if(kdn->get_dist(SR[i], SR[S_end - 1]) == n + 1) return false;
        }
        for(ui i = S_end;i < R_end;i++){
            if(((i - S_end) & 1023U) == 0 && check_time()) return false;
            if(kdn->get_dist(SR[i], SR[S_end - 1]) == n + 1) {
                Qv[quecnt++] = SR[i];
                is_in_q[SR[i]] = true;
                if(R_end - quecnt <= best_solution_size) {
                    return false;
                }
            }
        }
        while(quecnt > 0){
            if(check_time()) return false;
            ui u = Qv[--quecnt];
            kdn->delete_vertex(u, level);
            if(check_time()) return false;
            swap_SR(--R_end, SR_rid[u]);
            is_in_q[u] = false;
            for(ui i = 0;i < R_end;i++){
                if((i & 1023U) == 0 && check_time()) return false;
                if(is_in_q[SR[i]] == true) continue;
                if(kdn->get_knb(SR[i], level) < best_solution_size){
                    if(i < S_end)return false;
                    Qv[quecnt++] = SR[i];
                    is_in_q[SR[i]] = true;
                    if(R_end - quecnt <= best_solution_size) {
                        return false;
                    }
                }
            }
        }
        if(R_end <= best_solution_size) {
            return false;
        }else{
            return true;
        }
    }

    void swap_SR(ui i,ui j){
        ui tmp = SR[i];
        SR[i] = SR[j];
        SR[j] = tmp;
        assert(SR_rid[SR[i]] == j && SR_rid[SR[j]] == i);
        SR_rid[SR[i]] = i;
        SR_rid[SR[j]] = j;
    }

    void kclub(ui *idss,vector<ui> &kclub, ui forced_count = 1,
            bool rooted_ball_certified = false) {
        if(check_time()) return;
        this->ids = idss;
        best_solution_size = kclub.size();
        for(ui i  = 0;i < n;i++){
            if((i & 1023U) == 0 && check_time()) return;
            SR[i] = i;
            SR_rid[i] = i;
        }
        if(forced_count > n) forced_count = n;
        ui S_end = 0;
        ui R_end = n;
        ui level = 0;
        bool parent_was_closed = false;
        ui parent_closed_bound = best_solution_size;
        bool fuse_root_closure = false;
        for(ui forced = 0; forced < forced_count; ++forced) {
            if(check_time()) return;
            ui position = SR_rid[forced];
            if(position >= R_end) return;
            swap_SR(S_end, position);
            ++S_end;
            const bool certify_first_root = options.forced_closure
                    && rooted_ball_certified
                    && forced == 0 && forced_count == 1;
            if(certify_first_root) {
                // Defer the certified root's neighborhood closure so it can
                // share BB_search's minimum-degree scan.
                fuse_root_closure = true;
            } else {
                if(!move_u_to_S_and_prune(S_end, R_end, level,
                        parent_was_closed, parent_closed_bound)) return;
                parent_was_closed = true;
            }
            parent_closed_bound = best_solution_size;
            ++level;
        }
        if(forced_count == 0 && options.forced_closure
                && !forced_neighborhood_closure(0, R_end, level)) {
            return;
        }
        BB_search(S_end, R_end, level, 0, fuse_root_closure);
        if(best_solution_size > kclub.size()) {
            kclub.clear();
            for(ui i = 0;i < best_solution_size;i++) {
                kclub.push_back(idss[best_solution[i]]);
            }
        }
    }


};

#endif
