#ifndef _KDN_H_
#define _KDN_H_

#ifndef NDEBUG
#define NDEBUG
#endif

#include "Utility.h"
#include "Timer.h"
#include <cassert>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>

using namespace std;

class KdnStateError : public std::runtime_error {
public:
    explicit KdnStateError(const std::string &message)
        : std::runtime_error(message) {}
};

class kDN {
    struct kDNNode {
        ui dist;
        ui pre_edge;
        ui prev;
        ui next;
    };

    struct kDNhead {
        ui next;
        ui dist;
        ui num;
    };

public:
    ui n;
    ui K;
    Timer *time_timer;
    double time_limit_s;
    bool *external_time_out;
    bool time_out;
    kDNNode *nodes_list;
    kDNhead *heads_list;

    ui *level_id;

    ui *vis;
    ui *que;
    ui *upper_degree;
    ui *q1;
    ui *q2;
    ui *q3;

    bool *tag1;
    bool *tag2;

    [[noreturn]] void fail_state(const char *operation, const char *context,
            ui u, ui v, ui expected, ui actual) const {
        throw KdnStateError(std::string("kDN state error in ") + operation
                + " [" + (context == nullptr ? "unknown" : context) + "]"
                + ": u=" + std::to_string(u)
                + ", v=" + std::to_string(v)
                + ", expected=" + std::to_string(expected)
                + ", actual=" + std::to_string(actual));
    }

    void push_vertex(ui *buffer, ui &size, ui vertex, const char *context) const {
        if(vertex >= n || size >= n) {
            fail_state("bounded queue push", context, vertex, size, n - 1,
                    std::max(vertex, size));
        }
        buffer[size++] = vertex;
    }

    void check_list_step(ui owner, ui vertex, ui &steps,
            const char *context) const {
        if(vertex >= n || steps >= n) {
            fail_state("linked-list traversal", context, owner, vertex, n - 1,
                    std::max(vertex, steps));
        }
        ++steps;
    }

    static size_t node_entry_bytes() {
        return sizeof(kDNNode);
    }

    static std::uint64_t estimate_matrix_bytes(ui vertex_count) {
        const std::uint64_t count = static_cast<std::uint64_t>(vertex_count);
        if(count != 0 && count > std::numeric_limits<std::uint64_t>::max() / count) {
            return std::numeric_limits<std::uint64_t>::max();
        }
        std::uint64_t entries = count * count;
        if(entries == std::numeric_limits<std::uint64_t>::max()) {
            return std::numeric_limits<std::uint64_t>::max();
        }
        ++entries;
        if(entries > std::numeric_limits<std::uint64_t>::max() / node_entry_bytes()) {
            return std::numeric_limits<std::uint64_t>::max();
        }
        return entries * node_entry_bytes();
    }

    void release_memory() {
        delete[] nodes_list;
        nodes_list = nullptr;
        delete[] heads_list;
        heads_list = nullptr;
        delete[] level_id;
        level_id = nullptr;
        delete[] vis;
        vis = nullptr;
        delete[] que;
        que = nullptr;
        delete[] upper_degree;
        upper_degree = nullptr;
        delete[] q1;
        q1 = nullptr;
        delete[] q2;
        q2 = nullptr;
        delete[] q3;
        q3 = nullptr;
        delete[] tag1;
        tag1 = nullptr;
        delete[] tag2;
        tag2 = nullptr;
    }

    size_t row_offset(ui u) const {
        return static_cast<size_t>(u) * static_cast<size_t>(n);
    }

    size_t node_index(ui u, ui v) const {
        return row_offset(u) + static_cast<size_t>(v);
    }

    size_t head_index(ui u, ui dist) const {
        return static_cast<size_t>(u) * (static_cast<size_t>(K) + 1)
                + static_cast<size_t>(dist);
    }

    ui get_dist(ui u, ui v) const {
        if(u >= n || v >= n) {
            fail_state("get_dist", "vertex index", u, v, n - 1,
                    std::max(u, v));
        }
        return nodes_list[node_index(u, v)].dist;
    }

    bool check_time() {
        if(time_out) return true;
        if(stop_requested()) {
            time_out = true;
            if(external_time_out != nullptr) *external_time_out = true;
            return true;
        }
        if(external_time_out != nullptr && *external_time_out) {
            time_out = true;
            return true;
        }
        if(time_timer != nullptr && time_limit_s >= 0.0
                && time_timer->elapsed() / 1000000.0 >= time_limit_s) {
            time_out = true;
            if(external_time_out != nullptr) *external_time_out = true;
            return true;
        }
        return false;
    }

    kDN(ui _n,ui _k,const vector<pair<ui, ui>> &edges_list,
            Timer *_time_timer = nullptr, double _time_limit_s = -1.0,
            bool *_external_time_out = nullptr) {
        n = _n;
        K = _k;
        time_timer = _time_timer;
        time_limit_s = _time_limit_s;
        external_time_out = _external_time_out;
        time_out = false;
        nodes_list = nullptr;
        heads_list = nullptr;
        level_id = nullptr;
        vis = nullptr;
        que = nullptr;
        upper_degree = nullptr;
        q1 = nullptr;
        q2 = nullptr;
        q3 = nullptr;
        tag1 = nullptr;
        tag2 = nullptr;
        if (n == 0 || K == 0) {
            printf("error: invalid params n=%u, K=%u\n", n, K);
            return;
        }
        try {
        const size_t n_size = static_cast<size_t>(n);
        if(n_size > (std::numeric_limits<size_t>::max() - 1) / n_size) {
            throw std::bad_array_new_length();
        }
        const size_t matrix_size = n_size * n_size;
        if(matrix_size + 1 > std::numeric_limits<size_t>::max() / sizeof(kDNNode)) {
            throw std::bad_array_new_length();
        }
        const size_t head_width = static_cast<size_t>(K) + 1;
        if(n_size > (std::numeric_limits<size_t>::max() - 1) / head_width) {
            throw std::bad_array_new_length();
        }
        const size_t heads_size = n_size * head_width + 1;
        nodes_list = new kDNNode[matrix_size + 1];
        heads_list = new kDNhead[heads_size];
        level_id = new ui[n + 1];
        vis = new ui[n + 1];
        que = new ui[n + 1];
        upper_degree = new ui[n + 1];
        q1 = new ui[n + 1];
        q2 = new ui[n + 1];
        q3 = new ui[n + 1];
        tag1 = new bool[n + 1];
        tag2 = new bool[n + 1];

        for(ui i = 0; i < n; i++) {
            for(ui j = 0; j < K+1; j++) {
                const size_t idx = head_index(i, j);
                heads_list[idx].next = n + 1;
                heads_list[idx].dist = j;
                heads_list[idx].num = 0;
            }
        }
        for(size_t i = 0; i < matrix_size; i++) {
            if((i & static_cast<size_t>(1048575U)) == 0 && check_time()) return;
            nodes_list[i].dist = n + 1;
            nodes_list[i].pre_edge = 0;
            nodes_list[i].prev = n + 1;
            nodes_list[i].next = n + 1;
        }
        for(ui i = 0;i < n;i++) {
            level_id[i] = n + 1;
        }

        // Normalize here as a second line of defense.  kDN represents a simple
        // undirected graph and must not depend on every caller remembering to
        // remove self loops and parallel edges.
        vector<pair<ui, ui> > simple_edges;
        simple_edges.reserve(edges_list.size());
        for(const auto &edge : edges_list) {
            ui u = edge.first;
            ui v = edge.second;
            if(u >= n || v >= n) {
                fail_state("constructor", "input edge", u, v, n - 1, max(u, v));
            }
            if(u == v) continue;
            if(u > v) std::swap(u, v);
            simple_edges.push_back(std::make_pair(u, v));
        }
        std::sort(simple_edges.begin(), simple_edges.end());
        simple_edges.erase(std::unique(simple_edges.begin(), simple_edges.end()),
                simple_edges.end());

        // Build a compact read-only adjacency view for the all-source BFS below.
        // The linked lists are still initialized and maintained as before; CSR is
        // only used here to avoid pointer chasing through the dense kDN matrix.
        vector<ept> adj_start(n + 1, 0);
        for (const auto &edge : simple_edges) {
            ui u = edge.first;
            ui v = edge.second;
            ++adj_start[u + 1];
            ++adj_start[v + 1];
        }
        for (ui i = 1; i <= n; ++i) {
            adj_start[i] += adj_start[i - 1];
        }
        vector<ept> adj_cursor(adj_start);
        vector<ui> adjacency(adj_start[n]);
        for (const auto &edge : simple_edges) {
            ui u = edge.first;
            ui v = edge.second;
            adjacency[adj_cursor[u]++] = v;
            adjacency[adj_cursor[v]++] = u;
        }

        for (const auto &edge : simple_edges) {
            ui u = edge.first;
            ui v = edge.second;
            add_to_list(u, v, 1, 1, "constructor edge");
            add_to_list(v, u, 1, 1, "constructor edge reverse");
        }



        ui head,tail;

        for (ui i = 0; i < n; i++) {
            if(check_time()) return;
            for(ui j = 0; j < n; j++) {
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            push_vertex(que, tail, i, "constructor bfs root");
            vis[i] = 0;
            upper_degree[i] = 0;
            while(head < tail&&head < n) {
                ui u = que[head++];
                assert(tail <= n);
                if(vis[u] == K) continue;
                for(ept p = adj_start[u]; p < adj_start[u + 1]; ++p) {
                    if((p & 4095UL) == 0 && check_time()) return;
                    ui v = adjacency[p];
                    assert(v < n);
                    if(vis[v] == vis[u] + 1) {
                        upper_degree[v]++;
                    }
                    if(vis[v] == n + 1) {
                        vis[v] = vis[u] + 1;
                        push_vertex(que, tail, v, "constructor bfs frontier");
                        upper_degree[v]++;
                    }
                }
            }
            ui cnt = 0;
            for(ui j = 0;j < tail;j++) {
                ui u = que[j];
                assert(u < n);
                if(j == 0)assert(u == i);
                if(vis[u] == 1) {
                    cnt++;
                    assert(upper_degree[u] == 1);
                    assert(nodes_list[node_index(u, i)].dist == 1
                            && nodes_list[node_index(u, i)].dist == 1);
                    continue;
                }
                add_to_list(i,u,vis[u],upper_degree[u], "constructor bfs");
            }
            assert(cnt == heads_list[head_index(i, 1)].num);
        }



        // if(check_matrix_init(edges_list)){
        //     printf("check_matrix success\n");
        // }else{
        //     printf("check_matrix failed\n");
        // }
        return;
        } catch(...) {
            release_memory();
            throw;
        }
    }

    ~kDN() {
        release_memory();
    }

    //add v to u's k-distance neighbor list
    bool add_to_list(ui u,ui v,ui dist,ui pre_edge,
            const char *context = "unspecified") {

        if (dist > K || u >= n || v >= n || (u == v && dist != 0)) {
            fail_state("add_to_list", context, u, v, K, dist);
        }
        const size_t pos = node_index(u, v);
        if(nodes_list[pos].dist != n + 1) {
            // There is no valid linked-list operation that inserts the same
            // ordered pair twice.  Treat this as an internal state error rather
            // than making insertion idempotent and hiding a broken delete/add
            // sequence.
            fail_state("duplicate add_to_list", context, u, v, n + 1,
                    nodes_list[pos].dist);
        }
        if(u == v){
            nodes_list[pos].dist = 0;
            nodes_list[pos].pre_edge = 0;
            nodes_list[pos].prev = n + 1;
            nodes_list[pos].next = n + 1;
            return true;
            // if(u == v&&v == 0){
            //     printf("%u %u %u %u %u %u\n", u, v, dist, pre_edge, nodes_list[pos].prev, nodes_list[pos].next);
            // }
        }

        assert(dist <= K);
        assert(u < n && v < n);

        nodes_list[pos].dist = dist;
        nodes_list[pos].pre_edge = pre_edge;
        const size_t head_pos = static_cast<size_t>(u) * (static_cast<size_t>(K) + 1) + dist;
        ui head_next = heads_list[head_pos].next;

        if(head_next != n + 1) {
            if(head_next >= n) {
                fail_state("invalid list head", context, u, head_next, n - 1,
                        head_next);
            }
            const size_t head_next_pos = node_index(u, head_next);
            if(nodes_list[head_next_pos].prev != n + 1) {
                fail_state("invalid list head prev", context, u, head_next,
                        n + 1, nodes_list[head_next_pos].prev);
            }
            nodes_list[head_next_pos].prev = v;
            nodes_list[pos].next = head_next;
            nodes_list[pos].prev = n + 1;
            heads_list[head_pos].next = v;
        }else{
            nodes_list[pos].next = n + 1;
            nodes_list[pos].prev = n + 1;
            heads_list[head_pos].next = v;
        }


        if(heads_list[head_pos].num >= n) {
            fail_state("list size overflow", context, u, v, n - 1,
                    heads_list[head_pos].num);
        }
        heads_list[head_pos].num++;
        return true;
    }

    void add_vertex_in_order(ui u,ui level){
        if(check_time()) return;
        if(u >= n) {
            fail_state("add_vertex_in_order", "vertex index", u, u, n - 1, u);
        }
        if(level_id[u] != level) {
            fail_state("add_vertex_in_order", "deleted level", u, u, level,
                    level_id[u]);
        }
        level_id[u] = n + 1;
        bool *is_in_q1 = tag1;
        bool *is_in_q2 = tag2;
        kDNNode *u_row = nodes_list + row_offset(u);
        ui next = heads_list[head_index(u, 1)].next;
        ui direct_walk = 0;
        while(next != n + 1) {
            if(check_time()) return;
            check_list_step(u, next, direct_walk,
                    "add_vertex_in_order direct neighbors");
            ui v = next;
            next = u_row[v].next;
            add_to_list(v,u,1,1, "add_vertex_in_order direct neighbor");
            if(level_id[v] <= level) {
                // next has already been saved, so removing v from u's list
                // cannot disturb the traversal order.
                delete_from_list(u,v);
            }
        }
        ui q1n,q2n;

        memset(is_in_q1, false, sizeof(bool) * n);
        memset(is_in_q2, false, sizeof(bool) * n);
        ui tail = 1;
        for(ui i = 1;i <= K;i++){
            if(check_time()) return;
            ui head = heads_list[head_index(u, i)].next;
            ui snapshot_walk = 0;
            while(head != n + 1) {
                if(check_time()) return;
                check_list_step(u, head, snapshot_walk,
                        "add_vertex_in_order snapshot");
                ui v = head;
                head = u_row[v].next;
                vis[v] = i;
                push_vertex(que, tail, v, "add_vertex_in_order snapshot");

            }
        }

        for(ui i = 1;i < tail;i++) {
            if(check_time()) return;
            ui v = que[i];

            assert(v < n);
            assert(level_id[v] > level);
            ui u_v_level = vis[v];
            if(vis[v] <= 0) continue;
            kDNNode *v_row = nodes_list + row_offset(v);
            q1n = 0;
            q2n = 0;
            ui u_pre_edge = 0;
            ui next = heads_list[head_index(u, 1)].next;
            ui neighbor_walk = 0;
            while(next != n + 1) {
                if(check_time()) return;
                check_list_step(u, next, neighbor_walk,
                        "add_vertex_in_order source neighbors");
                ui x = next;
                next = u_row[x].next;
                if(level_id[x] <= level) continue;
                ui vx_dist = v_row[x].dist;
                if(vx_dist == u_v_level - 1)u_pre_edge++;
                if(vx_dist == u_v_level + 1)v_row[x].pre_edge++;
                if(vx_dist > u_v_level + 1&&is_in_q1[x] == false&&u_v_level + 1 <= K) {
                    if(vx_dist < n + 1)delete_from_list(v,x);
                    push_vertex(q1, q1n, x, "add_vertex_in_order q1");
                    is_in_q1[x] = true;
                }
            }
            if(u_pre_edge == 0) {
                cout << u << " " << v << " " << u_v_level << endl;
            }

            if(u_v_level > 1){
                assert(u_pre_edge != 0);

                if(add_to_list(v,u,u_v_level,u_pre_edge,
                        "add_vertex_in_order restore source") == false) {
                    printf("Error: Invalid parameters in add_to_list place 2: u=%u, v=%u, dist=%u\n", u, v, u_v_level);
                }
            }

            if(u_v_level == K)continue;
            for(ui j = u_v_level + 1;j <= K;j++) {
                if(check_time()) return;
                for(ui k = 0;k < q1n;k++){
                    if((k & 1023U) == 0 && check_time()) return;
                    ui x = q1[k];

                    ui w_pre_edge = 0;
                    kDNNode *x_row = nodes_list + row_offset(x);
                    ui next = heads_list[head_index(x, 1)].next;
                    ui frontier_walk = 0;
                    while(next != n + 1) {
                        if(check_time()) return;
                        check_list_step(x, next, frontier_walk,
                                "add_vertex_in_order frontier neighbors");
                        ui w = next;
                        next = x_row[w].next;
                        if(level_id[w] <= level) continue;
                        ui vw_dist = v_row[w].dist;
                        if(vw_dist == j - 1) w_pre_edge++;
                        if(vw_dist == j + 1) v_row[w].pre_edge++;
                        // There is no distance-(K+1) layer in kDN.  Building a
                        // frontier at the last layer only leaves stale q1 tags
                        // for the next source vertex; the frontier is never read.
                        if(j < K&&vw_dist > j + 1&&is_in_q2[w] == false&&is_in_q1[w] == false) {
                            if(vw_dist < n + 1)delete_from_list(v,w);
                            push_vertex(q2, q2n, w, "add_vertex_in_order q2");
                            is_in_q2[w] = true;
                        }
                    }
                    assert(w_pre_edge != 0);

                    if(add_to_list(v,x,j,w_pre_edge,
                            "add_vertex_in_order restore frontier") == false) {
                        printf("Error: Invalid parameters in add_to_list place 3: u=%u, v=%u, dist=%u\n", u, x, j);
                    }
                    assert(is_in_q1[x] == true);
                    is_in_q1[x] = false;
                }
                q1n = q2n;
                for(ui k = 0;k < q2n;k++) {
                    q1[k] = q2[k];
                    assert(is_in_q2[q2[k]] == true);
                    is_in_q2[q2[k]] = false;
                    is_in_q1[q2[k]] = true;
                }
                q2n = 0;
            }
        }

        return;
    }

    //delete v from u's k-distance neighbor list
    void delete_from_list(ui u,ui v){
        if(u >= n || v >= n) {
            fail_state("delete_from_list", "vertex index", u, v, n - 1,
                    std::max(u, v));
        }
        const size_t pos = node_index(u, v);
        if(nodes_list[pos].dist == n + 1) return;
        ui dist = nodes_list[pos].dist;
        if(dist > K) {
            fail_state("delete_from_list", "distance", u, v, K, dist);
        }
        const size_t head_pos = head_index(u, dist);
        nodes_list[pos].dist = n + 1;
        if(nodes_list[pos].prev != n + 1) {
            if(nodes_list[pos].prev >= n) {
                fail_state("delete_from_list", "prev", u, v, n - 1,
                        nodes_list[pos].prev);
            }
            nodes_list[row_offset(u) + nodes_list[pos].prev].next = nodes_list[pos].next;
        }else{
            if(heads_list[head_pos].next != v) {
                fail_state("delete_from_list", "head mismatch", u, v, v,
                        heads_list[head_pos].next);
            }
            heads_list[head_pos].next = nodes_list[pos].next;
        }
        if(nodes_list[pos].next != n + 1) {
            if(nodes_list[pos].next >= n) {
                fail_state("delete_from_list", "next", u, v, n - 1,
                        nodes_list[pos].next);
            }
            nodes_list[row_offset(u) + nodes_list[pos].next].prev = nodes_list[pos].prev;
        }
        if(heads_list[head_pos].num == 0) {
            fail_state("delete_from_list", "list size underflow", u, v, 1, 0);
        }
        heads_list[head_pos].num--;
        nodes_list[pos].next = n + 1;
        nodes_list[pos].prev = n + 1;
        nodes_list[pos].pre_edge = 0;
    }

    bool check(const vector<ui> *edge){
        ui head,tail;
        for(ui i = 0 ;i < n ;i++){
            for(ui j = 0 ;j < n ;j++){
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            push_vertex(que, tail, i, "check_matrix root");
            vis[i] = 0;
            while(head < tail&&head < n) {
                ui u = que[head++];
                assert(tail <= n);
                if(vis[u] == K) continue;
                for(ui j = 0; j < edge[u].size(); j++) {
                    ui v = edge[u][j];
                    assert(v < n);
                    if(vis[v] == vis[u] + 1) {
                        upper_degree[v]++;
                    }
                    if(vis[v] == n + 1) {
                        assert(upper_degree[v] == 0);
                        vis[v] = vis[u] + 1;
                        push_vertex(que, tail, v, "check_matrix frontier");
                        upper_degree[v]++;
                    }
                }
            }
            for(ui j = 1;j < tail;j++) {
                ui u = que[j];
                assert(u < n && u != i);
                if(nodes_list[node_index(i, u)].dist != vis[u]) {
                    printf("错误: 顶点%u到顶点%u的距离不一致\n", i, u);
                    printf("  矩阵中记录的距离: %u\n", nodes_list[node_index(i, u)].dist);
                    printf("  实际的距离: %u\n", vis[u]);

                    return false;
                }
                if(nodes_list[node_index(i, u)].pre_edge != upper_degree[u]) {
                    printf("错误: 顶点%u到顶点%u的pre_edge不一致\n", i, u);
                    printf("  矩阵中记录的pre_edge: %u\n", nodes_list[node_index(i, u)].pre_edge);
                    printf("  实际的pre_edge: %u\n", upper_degree[u]);

                    return false;
                }
            }

        }

        return true;
    }

    void add_vertex(ui u,ui level){
        if(u >= n) {
            fail_state("add_vertex", "vertex index", u, u, n - 1, u);
        }
        if(level_id[u] > level) {
            fail_state("add_vertex", "deleted level", u, u, level, level_id[u]);
        }
        level_id[u] = n + 1;
        bool *is_in_q1 = tag1;
        bool *is_in_q2 = tag2;
        for(ui i = 0; i < n; i++) {
            vis[i] = n + 1;
            upper_degree[i] = 0;
        }
        ui next = heads_list[head_index(u, 1)].next;
        vector<ui> to_delete;
        ui direct_walk = 0;
        while(next != n + 1) {
            check_list_step(u, next, direct_walk, "add_vertex direct neighbors");
            ui v = next;
            next = nodes_list[node_index(u, v)].next;
            add_to_list(v,u,1,1, "add_vertex direct neighbor");
            if(level_id[v] <= level) {
                to_delete.push_back(v);
            }
        }
        for(ui i = 0;i < to_delete.size();i++) {
            ui v = to_delete[i];
            assert(v < n);
            delete_from_list(u,v);
        }
        ui q1n,q2n;
        ui head,tail;
        head = tail = 0;
        push_vertex(que, tail, u, "add_vertex root");
        vis[u] = 0;
        upper_degree[u] = 0;

        while(head < tail&&head < n) {
            ui v = que[head++];
            assert(tail <= n&&v < n);
            next = heads_list[head_index(v, 1)].next;
            if(vis[v] == K) continue;

            ui bfs_walk = 0;
            while(next != n + 1) {
                check_list_step(v, next, bfs_walk, "add_vertex bfs neighbors");
                ui x = next;
                //if(u == 15)cout << x  << ' ' << v << endl;
                next = nodes_list[node_index(v, x)].next;
                if(level_id[x] <= level) continue;
                if(vis[x] == vis[v] + 1) {
                    upper_degree[x]++;
                }
                if(vis[x] == n + 1) {
                    assert(upper_degree[x] == 0);
                    vis[x] = vis[v] + 1;
                    push_vertex(que, tail, x, "add_vertex bfs frontier");
                    upper_degree[x]++;
                }

            }
        }
        assert(tail <= n);
        for(ui i = 0;i < n;i++) {
            //if(nodes_list[u * n + i].dist == 1||i == u) continue;
            nodes_list[node_index(u, i)].dist = n + 1;
            nodes_list[node_index(u, i)].pre_edge = 0;
            nodes_list[node_index(u, i)].prev = n + 1;
            nodes_list[node_index(u, i)].next = n + 1;
        }
        for(ui i = 0;i<=K;i++) {
            const size_t head_pos = head_index(u, i);
            heads_list[head_pos].next = n + 1;
            heads_list[head_pos].dist = i;
            heads_list[head_pos].num = 0;
        }
        for(ui i = 0;i < tail;i++) {
            ui v = que[i];
            assert(v < n);
            assert(level_id[v] > level);
            //if(nodes_list[u * n + v].dist <= 1) continue;
            if(add_to_list(u,v,vis[v],upper_degree[v],
                    "add_vertex rebuild source") == false) {
                printf("Error: Invalid parameters in add_to_list place 1: u=%u, v=%u, dist=%u\n", u, v, vis[v]);
            }
        }
        memset(is_in_q1, false, sizeof(bool) * n);
        memset(is_in_q2, false, sizeof(bool) * n);


        for(ui i = 1;i < tail;i++) {
            ui v = que[i];

            assert(v < n);
            assert(level_id[v] > level);
            ui u_v_level = vis[v];
            if(vis[v] <= 0) continue;
            q1n = 0;
            q2n = 0;
            ui u_pre_edge = 0;
            ui next = heads_list[head_index(u, 1)].next;
            ui neighbor_walk = 0;
            while(next != n + 1) {
                check_list_step(u, next, neighbor_walk,
                        "add_vertex source neighbors");
                ui x = next;
                next = nodes_list[node_index(u, x)].next;
                if(level_id[x] <= level) continue;
                if(nodes_list[node_index(v, x)].dist == u_v_level - 1)u_pre_edge++;
                if(nodes_list[node_index(v, x)].dist == u_v_level + 1)nodes_list[node_index(v, x)].pre_edge++;
                if(nodes_list[node_index(v, x)].dist > u_v_level + 1&&is_in_q1[x] == false&&u_v_level + 1 <= K) {
                    if(nodes_list[node_index(v, x)].dist < n + 1)delete_from_list(v,x);
                    push_vertex(q1, q1n, x, "add_vertex q1");
                    is_in_q1[x] = true;
                }
            }
            if(u_pre_edge == 0) {
                cout << u << " " << v << " " << u_v_level << endl;
            }

            if(u_v_level > 1){
                assert(u_pre_edge != 0);

                if(add_to_list(v,u,u_v_level,u_pre_edge,
                        "add_vertex restore source") == false) {
                    printf("Error: Invalid parameters in add_to_list place 2: u=%u, v=%u, dist=%u\n", u, v, u_v_level);
                }
            }

            if(u_v_level == K)continue;
            for(ui j = u_v_level + 1;j <= K;j++) {
                for(ui k = 0;k < q1n;k++){
                    ui x = q1[k];

                    ui w_pre_edge = 0;
                    ui next = heads_list[head_index(x, 1)].next;
                    ui frontier_walk = 0;
                    while(next != n + 1) {
                        check_list_step(x, next, frontier_walk,
                                "add_vertex frontier neighbors");
                        ui w = next;
                        next = nodes_list[node_index(x, w)].next;
                        if(level_id[w] <= level) continue;
                        if(nodes_list[node_index(v, w)].dist == j - 1) w_pre_edge++;
                        if(nodes_list[node_index(v, w)].dist == j + 1) nodes_list[node_index(v, w)].pre_edge++;
                        if(nodes_list[node_index(v, w)].dist > j + 1&&is_in_q2[w] == false&&is_in_q1[w] == false) {
                            if(nodes_list[node_index(v, w)].dist < n + 1)delete_from_list(v,w);
                            push_vertex(q2, q2n, w, "add_vertex q2");
                            is_in_q2[w] = true;
                        }
                    }
                    assert(w_pre_edge != 0);

                    if(add_to_list(v,x,j,w_pre_edge,
                            "add_vertex restore frontier") == false) {
                        printf("Error: Invalid parameters in add_to_list place 3: u=%u, v=%u, dist=%u\n", u, x, j);
                    }
                    assert(is_in_q1[x] == true);
                    is_in_q1[x] = false;
                }
                q1n = q2n;
                for(ui k = 0;k < q2n;k++) {
                    q1[k] = q2[k];
                    assert(is_in_q2[q2[k]] == true);
                    is_in_q2[q2[k]] = false;
                    is_in_q1[q2[k]] = true;
                }
                q2n = 0;
            }
        }

        return;
    }

    void delete_vertex(ui u,ui level){
        if(check_time()) return;
        if(u >= n) {
            fail_state("delete_vertex", "vertex index", u, u, n - 1, u);
        }
        level_id[u] = level;
        ui neighbors_n = 0;
        kDNNode *u_row = nodes_list + row_offset(u);
        for(ui i = 1;i <= K;i++) {
            const size_t head_pos = head_index(u, i);
            ui next = heads_list[head_pos].next;
            ui walk_count = 0;
            while(next != n + 1) {
                if(check_time()) return;
                if(next >= n || walk_count++ >= n || neighbors_n >= n) {
                    fail_state("list traversal", "delete_vertex neighbors",
                            u, next, n, std::max(walk_count, neighbors_n));
                }
                push_vertex(que, neighbors_n, next, "delete_vertex neighbors");
                next = u_row[next].next;
            }
        }
        // q1 preserve the vertices to be delete in current level
        // q2 preserve the vertices to be delete in next level
        // q3 preserve the vertices to be determined the level
        bool *is_in_q2 = tag1;
        memset(is_in_q2, false, sizeof(bool) * n);
        ui q1n ,q2n ,q3n;
        for(ui i = 0;i < neighbors_n;i++) {
            if(check_time()) return;
            ui v = que[i];
            assert(v < n);
            kDNNode *v_row = nodes_list + row_offset(v);
            assert(v_row[u].dist != n + 1);
            if(level_id[v] <= level)continue;
            ui u_v_dist = v_row[u].dist;
            delete_from_list(v,u);
            if(u_v_dist == K)continue;
            q1n = q2n = q3n = 0;
            ui next = heads_list[head_index(u, 1)].next;
            ui neighbor_walk = 0;
            while(next != n + 1) {
                if(check_time()) return;
                check_list_step(u, next, neighbor_walk,
                        "delete_vertex source neighbors");
                ui x = next;
                next = u_row[x].next;
                if(level_id[x] <= level) continue;
                if(x == v) continue;
                kDNNode &vx = v_row[x];
                if(vx.dist == n + 1) {
                    continue;
                }
                if(vx.pre_edge == 0) {
                    fail_state("delete_vertex", "zero pre_edge", v, x, 1, 0);
                }
                if(vx.dist == u_v_dist) continue;
                if(vx.dist == u_v_dist + 1) vx.pre_edge--;
                if(vx.pre_edge == 0 && vx.dist == u_v_dist + 1 && is_in_q2[x] == false) {
                    push_vertex(q2, q2n, x, "delete_vertex initial q2");
                    is_in_q2[x] = true;
                }
            }
            for(ui j = 0;j < q2n;j++) {
                push_vertex(q1, q1n, q2[j], "delete_vertex q2 to q1");
                is_in_q2[q2[j]] = false;
            }
            q2n = 0;
            for(ui j = u_v_dist + 1;j <= K;j++) {
                if(check_time()) return;
                for(ui k = 0;k < q1n;k++) {
                    if((k & 1023U) == 0 && check_time()) return;
                    ui x = q1[k];
                    kDNNode *x_row = nodes_list + row_offset(x);
                    ui next = heads_list[head_index(x, 1)].next;
                    ui frontier_walk = 0;
                    while(next != n + 1) {
                        if(check_time()) return;
                        check_list_step(x, next, frontier_walk,
                                "delete_vertex frontier neighbors");
                        ui w = next;
                        next = x_row[w].next;
                        if(level_id[w] <= level) continue;
                        if(w == v&&w == u) continue;
                        kDNNode &vw = v_row[w];
                        if(vw.dist == j + 1 && vw.pre_edge) vw.pre_edge--;
                        if(vw.pre_edge == 0 && vw.dist == j + 1 && is_in_q2[w] == false) {
                            push_vertex(q2, q2n, w, "delete_vertex next q2");
                            is_in_q2[w] = true;
                        }
                    }
                    delete_from_list(v,x);
                }
                for(ui k = 0;k < q3n;k++) {
                    if((k & 1023U) == 0 && check_time()) return;
                    ui x = q3[k];


                    ui v_pre_edge = 0;
                    kDNNode *x_row = nodes_list + row_offset(x);
                    ui next = heads_list[head_index(x, 1)].next;
                    ui alternate_walk = 0;
                    while(next != n + 1) {
                        if(check_time()) return;
                        check_list_step(x, next, alternate_walk,
                                "delete_vertex alternate neighbors");
                        ui w = next;
                        next = x_row[w].next;
                        if(level_id[w] <= level) continue;
                        if(v_row[w].dist == j - 1) v_pre_edge++;
                    }
                    if(v_pre_edge!=0) {
                        if(add_to_list(v,x,j,v_pre_edge,
                                "delete_vertex alternate path") == false) {
                            printf("Error: Invalid parameters in add_to_list place 4: u=%u, v=%u, dist=%u\n", x, v, j);
                        }

                        q3[k] = q3[q3n - 1];
                        q3n--;
                        k--;
                    }
                }
                for(ui k = 0;k < q1n;k++) {
                    push_vertex(q3, q3n, q1[k], "delete_vertex q1 to q3");
                }
                for(ui k = 0;k < q2n;k++) {
                    q1[k] = q2[k];
                    assert(is_in_q2[q2[k]] == true);
                    is_in_q2[q2[k]] = false;
                }
                q1n = q2n;
                q2n = 0;
            }
        }
        return;
    }

    void printNodelist(ui u){
        if(u >= n) {
            printf("Error: Invalid vertex index in printNodelist: u=%u\n", u);
            return;
        }
        for(ui i = 0;i < n;i++) {
            size_t pos = node_index(u, i);
            printf("u=%u, v=%u, dist=%u, pre_edge=%u, prev=%u, next=%u \n", u, i, nodes_list[pos].dist, nodes_list[pos].pre_edge, nodes_list[pos].prev, nodes_list[pos].next);
        }
    }

    bool check_matrix_init(const vector<pair<ui,ui>> edge_list){
        vector<ui> *edge = new vector<ui>[n];
        bool *is_deleted = new bool[n];
        memset(is_deleted, false, sizeof(bool) * n);
        for(ui i = 0;i < edge_list.size();i++) {
            ui u = edge_list[i].first;
            ui v = edge_list[i].second;
            if(u >= n || v >= n) {
                printf("Error: Invalid vertex indices in check_matrix: u=%u, v=%u\n", u, v);
                delete[] edge;
                return false;
            }
            edge[u].push_back(v);
            edge[v].push_back(u);
        }
        bool result = check_matrix(edge,is_deleted);
        delete[] edge;
        delete[] is_deleted;
        return result;
    }

    bool check_matrix(const vector<ui> *edge,const bool *is_deleted){
        ui level_num[K + 1];
        //以下的for循环主要检查kdn矩阵的基本结构信息以及链表信息
        for(ui i = 0; i < n; i++) {
            if(is_deleted[i] == true) continue;
            for(ui j = 0; j <= K; j++) level_num[j] = 0;
            if(nodes_list[node_index(i, i)].dist != 0) {
                printf("错误: 顶点%u到自身的距离应为0,但实际是%u\n",
                    i, nodes_list[node_index(i, i)].dist);
                return false;
            }
            for(ui j = 0; j < n; j++) {
                if(i == j) continue;

                if(is_deleted[j] == true) continue;
                if(nodes_list[node_index(i, j)].dist != nodes_list[node_index(j, i)].dist) {
                    printf("错误: 顶点%u到顶点%u的距离不对称\n", i, j);
                    printf("  i到j的距离: %u\n", nodes_list[node_index(i, j)].dist);
                    printf("  j到i的距离: %u\n", nodes_list[node_index(j, i)].dist);
                    return false;
                }
                if(nodes_list[node_index(i, j)].dist <= K)level_num[nodes_list[node_index(i, j)].dist]++;
            }
            for(ui j = 1;j <= K;j++) {
                if(level_num[j] != heads_list[head_index(i, j)].num) {
                    printf("错误: 顶点%u的第%u层级节点数不一致\n", i, j);
                    printf("  矩阵中记录的节点数: %u\n", level_num[j]);
                    printf("  实际的节点数: %u\n", heads_list[head_index(i, j)].num);

                    printf("  矩阵中第%u层的顶点: ", j);
                    for(ui k = 0;k < n;k++) {
                        if(nodes_list[node_index(i, k)].dist == j) {
                            printf("%u ",  k);
                        }
                    }
                    printf("\n");
                    printf("  实际第%u层的顶点: ", j);
                    ui next = heads_list[head_index(i, j)].next;
                    while(next != n + 1) {
                        printf("%u ", next);
                        assert(next < n);
                        next = nodes_list[node_index(i, next)].next;
                    }
                    printf("\n");

                    return false;
                }
            }

            for(ui j = 0;j <= K;j++) {
                const size_t head_pos = head_index(i, j);
                ui next = heads_list[head_pos].next;
                if(j == 0){
                    if(next != n + 1) {
                        printf("错误: 顶点%u的0层邻居链表不为空，起始顶点为%u\n",
                            i, next);
                        return false;
                    }
                }else{
                    ui cnt = 0;
                    while(next != n + 1) {
                        cnt ++;
                        ui v = next;
                        assert(v < n);
                        next = nodes_list[node_index(i, v)].next;
                        if(is_deleted[v] == true) {
                            continue;
                        }
                        if(nodes_list[node_index(i, v)].dist != j) {
                            printf("错误: 顶点%u的第%u层邻居链表不一致\n", i, j);
                            printf("  矩阵中记录的距离: %u\n", nodes_list[node_index(i, v)].dist);
                            printf("  实际的距离: %u\n", j);
                            return false;
                        }
                        if(cnt > n) {
                            printf("错误: 顶点%u的第%u层邻居链表长度超过限制,存在循环\n", i, j);
                            return false;
                        }
                    }
                    if(cnt != heads_list[head_pos].num) {
                        printf("错误: 顶点%u的第%u层链表长度(%u)与记录值(%u)不一致\n",
                            i, j, cnt, heads_list[head_pos].num);
                        printf("\n");
                        return false;
                    }
                }
            }
        }
        ui head,tail;

        for(ui i = 0;i < n;i++){
            if(is_deleted[i] == true) continue;
            for(ui j = 0;j < n;j++){
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            push_vertex(que, tail, i, "matrix check root");
            vis[i] = 0;
            upper_degree[i] = 0;
            while(head < tail&&head < n) {
                ui u = que[head++];
                assert(u < n);
                if(vis[u] == K) continue;
                for(ui j = 0;j < edge[u].size();j++) {
                    ui v = edge[u][j];
                    assert(v < n);
                    if(is_deleted[v] == true) continue;

                    if(vis[v] == vis[u] + 1) {
                        upper_degree[v]++;
                    }
                    if(vis[v] == n + 1) {
                        assert(upper_degree[v] == 0);
                        vis[v] = vis[u] + 1;

                        push_vertex(que, tail, v, "matrix check frontier");
                        upper_degree[v]++;
                    }
                }
            }
            assert(tail <= n);
            for(ui j = 1;j < tail;j++) {
                ui v = que[j];
                assert(v < n && v != i && is_deleted[v] == false);
                if(nodes_list[node_index(i, v)].dist != vis[v]) {
                    printf("错误: 顶点%u到顶点%u的距离不一致\n", i, v);
                    printf("  矩阵中记录的距离: %u\n", nodes_list[node_index(i, v)].dist);
                    printf("  实际的距离: %u\n", vis[v]);
                    return false;
                }
                if(nodes_list[node_index(i, v)].pre_edge != upper_degree[v]) {
                    printf("错误: 顶点%u到顶点%u的pre_edge不一致\n", i, v);
                    printf("  矩阵中记录的pre_edge: %u\n", nodes_list[node_index(i, v)].pre_edge);
                    printf("  实际的pre_edge: %u\n", upper_degree[v]);
                    return false;
                }
            }
        }
        return true;
    }

    ui get_knb(ui u,ui level){
        if(u >= n) {
            fail_state("get_knb", "vertex index", u, u, n - 1, u);
        }
        if(level > level_id[u]){
            fail_state("get_knb", "level", u, u, level_id[u], level);
        }
        ui ret = 0;
        for(ui i = 1;i <= K;i++){
            if(heads_list[head_index(u, i)].num > n - ret) {
                fail_state("get_knb", "list count", u, i, n - ret,
                        heads_list[head_index(u, i)].num);
            }
            ret += heads_list[head_index(u, i)].num;
        }
        return ret;
    }

};


#endif // _KDN_H_
