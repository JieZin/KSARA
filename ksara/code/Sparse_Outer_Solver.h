#ifndef _SPARSE_OUTER_SOLVER_H_
#define _SPARSE_OUTER_SOLVER_H_

#include "Bnb_Solver.h"
#include "Timer.h"
#include "Utility.h"

#include <cstdint>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

class SparseOuterSolver {
public:
    struct Stats {
        std::uint64_t nodes = 0;
        std::uint64_t include_branches = 0;
        std::uint64_t exclude_branches = 0;
        std::uint64_t bound_prunes = 0;
        std::uint64_t infeasible_prunes = 0;
        std::uint64_t propagated_vertices = 0;
        std::uint64_t candidate_ball_prunes = 0;
        std::uint64_t bfs_calls = 0;
        std::uint64_t kdn_handoffs = 0;
        std::uint64_t kdn_rejected_by_estimate = 0;
        std::uint64_t kdn_bad_alloc_fallbacks = 0;
        ui max_depth = 0;
        ui max_handoff_vertices = 0;
    };

private:
    ui n;
    ui K;
    std::uint64_t kdn_budget_bytes;
    ui kdn_vertex_limit;
    Timer *timer;
    double time_limit_s;
    bool *external_time_out;
    BnbOptions bnb_options;

    std::vector<ept> adj_start;
    std::vector<ui> adjacency;
    const std::vector<std::pair<ui, ui> > &edge_list;
    std::vector<ui> outer_to_graph;
    std::vector<ui> static_degree;

    std::vector<char> active;
    std::vector<char> forced;
    std::vector<ui> forced_vertices;
    std::vector<ui> deleted_stack;
    ui active_count;

    std::vector<ui> bfs_seen;
    std::vector<ui> bfs_distance;
    std::vector<ui> bfs_queue;
    ui bfs_epoch;

    std::vector<ui> handoff_ids;
    std::vector<ui> handoff_rid;
    std::vector<std::pair<ui, ui> > handoff_edges;

    std::vector<ui> *incumbent;

    bool check_time() {
        if(external_time_out != nullptr && *external_time_out) return true;
        if(stop_requested()
                || (timer != nullptr && timer->elapsed() / 1000000.0 >= time_limit_s)) {
            if(external_time_out != nullptr) *external_time_out = true;
            return true;
        }
        return false;
    }

    ui next_bfs_epoch() {
        if(++bfs_epoch == 0) {
            std::fill(bfs_seen.begin(), bfs_seen.end(), 0);
            bfs_epoch = 1;
        }
        return bfs_epoch;
    }

    ui bfs_k_ball(ui source) {
        stats.bfs_calls++;
        const ui epoch = next_bfs_epoch();
        ui head = 0;
        ui tail = 0;
        bfs_queue[tail++] = source;
        bfs_seen[source] = epoch;
        bfs_distance[source] = 0;

        while(head < tail) {
            if((head & 1023U) == 0 && check_time()) return 0;
            ui u = bfs_queue[head++];
            if(bfs_distance[u] == K) continue;
            for(ept p = adj_start[u]; p < adj_start[u + 1]; ++p) {
                if((p & 4095UL) == 0 && check_time()) return 0;
                ui v = adjacency[p];
                if(!active[v] || bfs_seen[v] == epoch) continue;
                bfs_seen[v] = epoch;
                bfs_distance[v] = bfs_distance[u] + 1;
                bfs_queue[tail++] = v;
            }
        }
        return tail;
    }

    void deactivate(ui vertex) {
        if(!active[vertex]) return;
        active[vertex] = 0;
        deleted_stack.push_back(vertex);
        --active_count;
    }

    void rollback_deleted(size_t mark) {
        while(deleted_stack.size() > mark) {
            ui vertex = deleted_stack.back();
            deleted_stack.pop_back();
            active[vertex] = 1;
            ++active_count;
        }
    }

    bool propagate_forced_vertices() {
        bool changed;
        do {
            changed = false;
            for(ui source : forced_vertices) {
                if(check_time()) return false;
                if(!active[source]) {
                    stats.infeasible_prunes++;
                    return false;
                }
                ui ball_size = bfs_k_ball(source);
                if(check_time()) return false;
                if(ball_size <= incumbent->size()) {
                    stats.bound_prunes++;
                    return false;
                }
                const ui epoch = bfs_epoch;
                for(ui required : forced_vertices) {
                    if(!active[required] || bfs_seen[required] != epoch) {
                        stats.infeasible_prunes++;
                        return false;
                    }
                }
                for(ui v = 0; v < n; ++v) {
                    if((v & 4095U) == 0 && check_time()) return false;
                    if(active[v] && bfs_seen[v] != epoch) {
                        deactivate(v);
                        stats.propagated_vertices++;
                        changed = true;
                    }
                }
            }
        } while(changed);
        return true;
    }

    ui prune_candidates_by_ball() {
        ui removed = 0;
        for(ui v = 0; v < n; ++v) {
            if((v & 1023U) == 0 && check_time()) return removed;
            if(!active[v] || forced[v]) continue;
            ui ball_size = bfs_k_ball(v);
            if(check_time()) return removed;
            if(ball_size <= incumbent->size()) {
                deactivate(v);
                ++removed;
                ++stats.candidate_ball_prunes;
            }
        }
        return removed;
    }

    bool kdn_fits() const {
        if(active_count > kdn_vertex_limit) return false;
        if(kdn_budget_bytes == 0) return true;
        return kDN::estimate_matrix_bytes(active_count) <= kdn_budget_bytes;
    }

    void reduce_kdn_limit_after_bad_alloc() {
        if(active_count == 0) {
            kdn_vertex_limit = 0;
            return;
        }
        ui reduced = static_cast<ui>((static_cast<std::uint64_t>(active_count) * 9ULL) / 10ULL);
        if(reduced >= active_count) reduced = active_count - 1;
        if(reduced < kdn_vertex_limit) kdn_vertex_limit = reduced;
    }

    bool handoff_to_kdn() {
        try {
            handoff_ids.clear();
            handoff_edges.clear();
            std::fill(handoff_rid.begin(), handoff_rid.end(), n);
            handoff_ids.reserve(active_count);

            for(ui v : forced_vertices) {
                if(active[v]) {
                    handoff_rid[v] = handoff_ids.size();
                    handoff_ids.push_back(outer_to_graph[v]);
                }
            }
            const ui forced_count = handoff_ids.size();
            for(ui v = 0; v < n; ++v) {
                if(active[v] && !forced[v]) {
                    handoff_rid[v] = handoff_ids.size();
                    handoff_ids.push_back(outer_to_graph[v]);
                }
            }
            handoff_edges.reserve(edge_list.size());
            for(const auto &edge : edge_list) {
                if(edge.first < n && edge.second < n
                        && active[edge.first] && active[edge.second]) {
                    handoff_edges.push_back(std::make_pair(
                            handoff_rid[edge.first], handoff_rid[edge.second]));
                }
            }

            if(check_time()) return true;
            double remaining = time_limit_s;
            if(timer != nullptr) remaining -= timer->elapsed() / 1000000.0;
            if(remaining <= 0.0) {
                if(external_time_out != nullptr) *external_time_out = true;
                return true;
            }

            stats.kdn_handoffs++;
            stats.max_handoff_vertices = std::max(stats.max_handoff_vertices, active_count);
            BnbSolver solver(active_count, K, handoff_edges, remaining,
                    bnb_options);
            solver.kclub(handoff_ids.data(), *incumbent, forced_count);
            dense_stats.merge(solver.stats);
            if(solver.time_out && external_time_out != nullptr) *external_time_out = true;
            return true;
        } catch(const std::bad_alloc &) {
            stats.kdn_bad_alloc_fallbacks++;
            reduce_kdn_limit_after_bad_alloc();
            return false;
        }
    }

    ui choose_branch_vertex() {
        typedef std::pair<ui, ui> DegreeVertex;
        std::priority_queue<DegreeVertex> candidates;
        const size_t sample_limit = 16;
        for(ui v = 0; v < n; ++v) {
            if(!active[v] || forced[v]) continue;
            DegreeVertex candidate(static_degree[v], v);
            if(candidates.size() < sample_limit) {
                candidates.push(candidate);
            } else if(candidate < candidates.top()) {
                candidates.pop();
                candidates.push(candidate);
            }
        }

        ui best_vertex = n;
        ui best_ball_size = std::numeric_limits<ui>::max();
        while(!candidates.empty()) {
            ui v = candidates.top().second;
            candidates.pop();
            ui ball_size = bfs_k_ball(v);
            if(check_time()) return n;
            if(ball_size < best_ball_size
                    || (ball_size == best_ball_size && v < best_vertex)) {
                best_ball_size = ball_size;
                best_vertex = v;
            }
        }
        if(best_vertex != n && best_ball_size == active_count) {
            // The sample did not find a vertex that shrinks the include branch.
            // Scan the remaining candidates before declaring the whole active
            // graph a k-club.  This path is expensive only when nearly every
            // K-ball already covers the full node.
            for(ui v = 0; v < n; ++v) {
                if(!active[v] || forced[v]) continue;
                ui ball_size = bfs_k_ball(v);
                if(check_time()) return n;
                if(ball_size < active_count) return v;
            }
            return n;
        }
        return best_vertex;
    }

    void save_active_solution() {
        if(active_count <= incumbent->size()) return;
        incumbent->clear();
        incumbent->reserve(active_count);
        for(ui v = 0; v < n; ++v) {
            if(active[v]) incumbent->push_back(outer_to_graph[v]);
        }
        publish_signal_best_size(active_count);
    }

    void search() {
        enum FrameStage {
            ENTER_NODE,
            AFTER_INCLUDE,
            AFTER_EXCLUDE
        };
        struct Frame {
            FrameStage stage;
            ui depth;
            ui pivot;
            size_t node_mark;
            size_t branch_mark;
        };

        std::vector<Frame> frames;
        frames.push_back({ENTER_NODE, 0, n, 0, 0});
        while(!frames.empty()) {
            Frame &frame = frames.back();
            if(frame.stage == AFTER_INCLUDE) {
                rollback_deleted(frame.branch_mark);
                if(!forced_vertices.empty() && forced_vertices.back() == frame.pivot) {
                    forced_vertices.pop_back();
                }
                forced[frame.pivot] = 0;
                if(check_time()) {
                    rollback_deleted(frame.node_mark);
                    frames.pop_back();
                    continue;
                }
                frame.branch_mark = deleted_stack.size();
                deactivate(frame.pivot);
                frame.stage = AFTER_EXCLUDE;
                stats.exclude_branches++;
                frames.push_back({ENTER_NODE, frame.depth + 1, n, 0, 0});
                continue;
            }
            if(frame.stage == AFTER_EXCLUDE) {
                rollback_deleted(frame.branch_mark);
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }

            if(check_time()) {
                frames.pop_back();
                continue;
            }
            stats.nodes++;
            stats.max_depth = std::max(stats.max_depth, frame.depth);
            frame.node_mark = deleted_stack.size();

            if(active_count <= incumbent->size()) {
                stats.bound_prunes++;
                frames.pop_back();
                continue;
            }
            if(!propagate_forced_vertices()) {
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }
            if(check_time()) {
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }
            if(active_count <= incumbent->size()) {
                stats.bound_prunes++;
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }

            bool node_finished = false;
            if(kdn_fits() && handoff_to_kdn()) {
                node_finished = true;
            }
            while(!node_finished && !kdn_fits()) {
                stats.kdn_rejected_by_estimate++;
                ui removed = prune_candidates_by_ball();
                if(check_time()) {
                    node_finished = true;
                    break;
                }
                if(removed == 0) break;
                if(active_count <= incumbent->size()) {
                    stats.bound_prunes++;
                    node_finished = true;
                    break;
                }
                if(!propagate_forced_vertices()) {
                    node_finished = true;
                    break;
                }
            }
            if(!node_finished && kdn_fits() && handoff_to_kdn()) {
                node_finished = true;
            }
            if(node_finished) {
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }

            ui pivot = choose_branch_vertex();
            if(check_time()) {
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }
            if(pivot == n) {
                save_active_solution();
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }

            ui ball_size = bfs_k_ball(pivot);
            if(check_time()) {
                rollback_deleted(frame.node_mark);
                frames.pop_back();
                continue;
            }
            const ui pivot_epoch = bfs_epoch;
            frame.pivot = pivot;
            frame.branch_mark = deleted_stack.size();

            if(ball_size > incumbent->size()) {
                forced[pivot] = 1;
                forced_vertices.push_back(pivot);
                for(ui v = 0; v < n; ++v) {
                    if(active[v] && bfs_seen[v] != pivot_epoch) deactivate(v);
                }
                frame.stage = AFTER_INCLUDE;
                stats.include_branches++;
                frames.push_back({ENTER_NODE, frame.depth + 1, n, 0, 0});
            } else {
                stats.bound_prunes++;
                deactivate(pivot);
                frame.stage = AFTER_EXCLUDE;
                stats.exclude_branches++;
                frames.push_back({ENTER_NODE, frame.depth + 1, n, 0, 0});
            }
        }
    }

public:
    Stats stats;
    BnbStats dense_stats;

    SparseOuterSolver(ui vertex_count, ui k,
            const std::vector<std::pair<ui, ui> > &edges,
            const ui *graph_ids,
            std::uint64_t matrix_budget_bytes,
            Timer *global_timer,
            double global_time_limit_s,
            bool *time_out,
            ui maximum_kdn_vertices = std::numeric_limits<ui>::max(),
            const BnbOptions &_bnb_options = BnbOptions())
        : n(vertex_count), K(k), kdn_budget_bytes(matrix_budget_bytes),
          kdn_vertex_limit(std::min(vertex_count, maximum_kdn_vertices)), timer(global_timer),
          time_limit_s(global_time_limit_s), external_time_out(time_out),
          bnb_options(_bnb_options),
          edge_list(edges), outer_to_graph(graph_ids, graph_ids + vertex_count),
          static_degree(vertex_count, 0), active(vertex_count, 1),
          forced(vertex_count, 0), active_count(vertex_count),
          bfs_seen(vertex_count, 0), bfs_distance(vertex_count, 0),
          bfs_queue(vertex_count), bfs_epoch(0), handoff_rid(vertex_count, vertex_count),
          incumbent(nullptr) {
        adj_start.assign(static_cast<size_t>(n) + 1, 0);
        for(const auto &edge : edge_list) {
            if(edge.first >= n || edge.second >= n) continue;
            ++adj_start[edge.first + 1];
            ++adj_start[edge.second + 1];
            ++static_degree[edge.first];
            ++static_degree[edge.second];
        }
        for(ui i = 1; i <= n; ++i) adj_start[i] += adj_start[i - 1];
        std::vector<ept> cursor(adj_start);
        adjacency.resize(adj_start[n]);
        for(const auto &edge : edge_list) {
            if(edge.first >= n || edge.second >= n) continue;
            adjacency[cursor[edge.first]++] = edge.second;
            adjacency[cursor[edge.second]++] = edge.first;
        }

        if(n > 0) {
            forced[0] = 1;
            forced_vertices.push_back(0);
        }
        if(kdn_budget_bytes != 0) {
            const long double entries = static_cast<long double>(kdn_budget_bytes)
                    / static_cast<long double>(kDN::node_entry_bytes());
            const ui estimated_limit = entries >= static_cast<long double>(
                    std::numeric_limits<ui>::max()) * std::numeric_limits<ui>::max()
                    ? std::numeric_limits<ui>::max()
                    : static_cast<ui>(std::sqrt(entries));
            kdn_vertex_limit = std::min(kdn_vertex_limit, estimated_limit);
            while(kdn_vertex_limit > 0
                    && kDN::estimate_matrix_bytes(kdn_vertex_limit) > kdn_budget_bytes) {
                --kdn_vertex_limit;
            }
            while(kdn_vertex_limit < n
                    && kdn_vertex_limit < maximum_kdn_vertices
                    && kDN::estimate_matrix_bytes(kdn_vertex_limit + 1) <= kdn_budget_bytes) {
                ++kdn_vertex_limit;
            }
        }
    }

    void solve(std::vector<ui> &best_solution) {
        incumbent = &best_solution;
        if(n == 0 || active_count <= incumbent->size()) return;
        search();
    }
};

#endif
