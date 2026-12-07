#ifndef _KDN_H_
#define _KDN_H_


#include "Utility.h"
#include <cassert>
#include <cstdio>

using namespace std;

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
    kDNNode *nodes_list;
    kDNhead *heads_list;

    ui *level_id;


    kDN(ui _n,ui _k,const vector<pair<ui, ui>> &edges_list) {
        n = _n;
        K = _k;
        if (n == 0 || K == 0) {
            printf("error: invalid params n=%u, K=%u\n", n, K);
            nodes_list = nullptr;
            heads_list = nullptr;
            return;
        }
        long long matrix_size = (long long)n * n;
        nodes_list = new kDNNode[matrix_size + 1];
        heads_list = new kDNhead[(n) * (K + 1) + 1];
        level_id = new ui[n+1];

        for(ui i = 0; i < n; i++) {
            for(ui j = 0; j < K+1; j++) {
                ui idx = i * (K+1) + j;
                heads_list[idx].next = n + 1;
                heads_list[idx].dist = j;
                heads_list[idx].num = 0;
            }
        }
        for(ui i = 0; i < matrix_size; i++) {
            nodes_list[i].dist = n + 1;
            nodes_list[i].pre_edge = 0;
            nodes_list[i].prev = n + 1;
            nodes_list[i].next = n + 1;
        }

        for (const auto &edge : edges_list) {
            ui u = edge.first;
            ui v = edge.second;
            if (u >= n || v >= n) {
                printf("Error: Invalid vertex indices in init: u=%u, v=%u\n", u, v);
                continue;
            }
            add_to_list(u, v, 1, 1);
            add_to_list(v, u, 1, 1);
        }
        for(ui i = 0;i < n;i++) {
            level_id[i] = n + 1;
        }

        ui *vis = new ui[n];
        ui *que = new ui[n];
        ui *upper_degree = new ui[n];
        ui head,tail;

        for (ui i = 0; i < n; i++) {
            for(ui j = 0; j < n; j++) {
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            que[tail++] = i;
            vis[i] = 0;
            upper_degree[i] = 0;
            while(head < tail&&head < n) {
                ui u = que[head++];
                assert(tail <= n);
                if(vis[u] == K) continue;
                ui next = heads_list[u * (K + 1) + 1].next;
                while(next != n + 1&&tail <= n) {
                    ui v = next;
                    assert(v < n);
                    if(vis[v] == vis[u] + 1) {
                        upper_degree[v]++;
                    }
                    if(vis[v] == n + 1) {
                        vis[v] = vis[u] + 1;
                        que[tail++] = v;
                        upper_degree[v]++;
                    }
                    next = nodes_list[u * n + v].next;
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
                    assert(nodes_list[u * n + i].dist == 1&&nodes_list[u * n + i].dist == 1);
                    continue;
                }
                add_to_list(i,u,vis[u],upper_degree[u]);
            }
            assert(cnt == heads_list[i * (K + 1) + 1].num);
        }

        delete[] vis;
        delete[] que;
        delete[] upper_degree;
    }

    ~kDN() {
        if (nodes_list != nullptr) {
            delete[] nodes_list;
            nodes_list = nullptr;
        }
        if (heads_list != nullptr) {
            delete[] heads_list;
            heads_list = nullptr;
        }
        if (level_id != nullptr) {
            delete[] level_id;
            level_id = nullptr;
        }
    }

    //add v to u's k-distance neighbor list
    bool add_to_list(ui u,ui v,ui dist,ui pre_edge) {

        ui pos = u * n + v;
        if (dist > K || u >= n || v >= n) {
            printf("Error: Invalid parameters in add_to_list: u=%u, v=%u, dist=%u\n", u, v, dist);
            return false;
        }
        if(nodes_list[pos].dist != n + 1&&nodes_list[pos].dist != dist) {
            printf("Error: Invalid dist in add_to_list: u=%u, v=%u, dist=%u,actual dist = %u\n", u, v, dist, nodes_list[pos].dist);
            return false;
        }
        if(u == v){
            if(dist != 0) {
                printf("Error: Invalid dist in add_to_list: u=%u, v=%u, dist=%u\n", u, v, dist);
                return false;
            }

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
        ui head_pos = u * (K + 1) + dist;
        ui head_next = heads_list[head_pos].next;
        ui head_next_pos = u * n + head_next;

        if(head_next != n + 1) {
            assert(nodes_list[head_next_pos].prev == n + 1);
            nodes_list[head_next_pos].prev = v;
            nodes_list[pos].next = head_next;
            nodes_list[pos].prev = n + 1;
            heads_list[head_pos].next = v;
        }else{
            nodes_list[pos].next = n + 1;
            nodes_list[pos].prev = n + 1;
            heads_list[head_pos].next = v;
        }


        heads_list[head_pos].num++;
        return true;
    }

    //delete v from u's k-distance neighbor list
    void delete_from_list(ui u,ui v){
        if(u >= n || v >= n) {
            printf("Error: Invalid vertex indices in delete_from_list: u=%u, v=%u\n", u, v);
            return;
        }
        ui pos = u * n + v;
        if(nodes_list[pos].dist == n + 1) return;
        ui dist = nodes_list[pos].dist;
        if(dist > K) {
            printf("Error: Invalid dist in delete_from_list: %u\n", dist);
            return;
        }
        ui head_pos = u * (K + 1) + dist;
        nodes_list[pos].dist = n + 1;
        if(nodes_list[pos].prev != n + 1) {
            nodes_list[nodes_list[pos].prev + u * n].next = nodes_list[pos].next;
        }else{
            heads_list[head_pos].next = nodes_list[pos].next;
        }
        if(nodes_list[pos].next != n + 1) {
            nodes_list[nodes_list[pos].next + u * n].prev = nodes_list[pos].prev;
        }
        if(heads_list[head_pos].num > 0) {
            heads_list[head_pos].num--;
        }
        nodes_list[pos].next = n + 1;
        nodes_list[pos].prev = n + 1;
        nodes_list[pos].pre_edge = 0;
    }

    bool check(const vector<ui> *edge){
        ui *vis = new ui[n];
        ui *que = new ui[n];
        ui *upper_degree = new ui[n];
        ui head,tail;
        for(ui i = 0 ;i < n ;i++){
            for(ui j = 0 ;j < n ;j++){
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            que[tail++] = i;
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
                        que[tail++] = v;
                        upper_degree[v]++;
                    }
                }
            }
            for(ui j = 1;j < tail;j++) {
                ui u = que[j];
                assert(u < n && u != i);
                if(nodes_list[i * n + u].dist != vis[u]) {
                    printf("错误: 顶点%u到顶点%u的距离不一致\n", i, u);
                    printf("  矩阵中记录的距离: %u\n", nodes_list[i * n + u].dist);
                    printf("  实际的距离: %u\n", vis[u]);
                    delete[] vis;
                    delete[] que;
                    delete[] upper_degree;
                    return false;
                }
                if(nodes_list[i * n + u].pre_edge != upper_degree[u]) {
                    printf("错误: 顶点%u到顶点%u的pre_edge不一致\n", i, u);
                    printf("  矩阵中记录的pre_edge: %u\n", nodes_list[i * n + u].pre_edge);
                    printf("  实际的pre_edge: %u\n", upper_degree[u]);
                    delete[] vis;
                    delete[] que;
                    delete[] upper_degree;
                    return false;
                }
            }

        }
        delete[] vis;
        delete[] que;
        delete[] upper_degree;
        return true;
    }

    void add_vertex(ui u,ui level){
        if(u >= n) {
            printf("Error: Invalid vertex index in add_vertex: u=%u\n", u);
            return;
        }
        if(level_id[u] != level) {
            printf("Error: Add a vertex not in its deleted level in add_vertex: u=%u, level_id=%u\n", u, level_id[u]);
            return;
        }
        level_id[u] = n + 1;
        ui *vis = new ui[n];
        ui *que = new ui[n];
        ui *upper_degree = new ui[n];
        ui *q1 = new ui[n];
        ui *q2 = new ui[n];
        bool *is_in_q1 = new bool[n];
        bool *is_in_q2 = new bool[n];
        for(ui i = 0; i < n; i++) {
            vis[i] = n + 1;
            upper_degree[i] = 0;
        }
        ui next = heads_list[u * (K + 1) + 1].next;
        vector<ui> to_delete;
        while(next != n + 1) {
            ui v = next;
            assert(v < n);
            next = nodes_list[u * n + v].next;
            add_to_list(v,u,1,1);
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
        que[tail++] = u;
        vis[u] = 0;
        upper_degree[u] = 0;

        while(head < tail&&head < n) {
            ui v = que[head++];
            assert(tail <= n&&v < n);
            next = heads_list[v * (K + 1) + 1].next;
            if(vis[v] == K) continue;

            while(next != n + 1&&tail <= n) {
                ui x = next;
                assert(x < n);
                //if(u == 15)cout << x  << ' ' << v << endl;
                next = nodes_list[v * n + x].next;
                if(level_id[x] <= level) continue;
                if(vis[x] == vis[v] + 1) {
                    upper_degree[x]++;
                }
                if(vis[x] == n + 1) {
                    assert(upper_degree[x] == 0);
                    vis[x] = vis[v] + 1;
                    que[tail++] = x;
                    upper_degree[x]++;
                }

            }
        }
        assert(tail <= n);
        for(ui i = 0;i < n;i++) {
            //if(nodes_list[u * n + i].dist == 1||i == u) continue;
            nodes_list[u * n + i].dist = n + 1;
            nodes_list[u * n + i].pre_edge = 0;
            nodes_list[u * n + i].prev = n + 1;
            nodes_list[u * n + i].next = n + 1;
        }
        for(ui i = 0;i<=K;i++) {
            ui head_pos = u * (K + 1) + i;
            heads_list[head_pos].next = n + 1;
            heads_list[head_pos].dist = i;
            heads_list[head_pos].num = 0;
        }
        for(ui i = 0;i < tail;i++) {
            ui v = que[i];
            assert(v < n);
            assert(level_id[v] > level);
            //if(nodes_list[u * n + v].dist <= 1) continue;
            if(add_to_list(u,v,vis[v],upper_degree[v]) == false) {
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
            ui next = heads_list[u * (K + 1) + 1].next;
            while(next != n + 1) {
                ui x = next;
                assert(x < n);
                next = nodes_list[u * n + x].next;
                if(level_id[x] <= level) continue;
                if(nodes_list[v * n + x].dist == u_v_level - 1)u_pre_edge++;
                if(nodes_list[v * n + x].dist == u_v_level + 1)nodes_list[v * n + x].pre_edge++;
                if(nodes_list[v * n + x].dist > u_v_level + 1&&is_in_q1[x] == false&&u_v_level + 1 <= K) {
                    if(nodes_list[v * n + x].dist < n + 1)delete_from_list(v,x);
                    q1[q1n++] = x;
                    is_in_q1[x] = true;
                }
            }
            if(u_pre_edge == 0) {
                cout << u << " " << v << " " << u_v_level << endl;
            }

            if(u_v_level > 1){
                assert(u_pre_edge != 0);

                if(add_to_list(v,u,u_v_level,u_pre_edge) == false) {
                    printf("Error: Invalid parameters in add_to_list place 2: u=%u, v=%u, dist=%u\n", u, v, u_v_level);
                }
            }

            if(u_v_level == K)continue;
            for(ui j = u_v_level + 1;j <= K;j++) {
                for(ui k = 0;k < q1n;k++){
                    ui x = q1[k];

                    ui w_pre_edge = 0;
                    ui next = heads_list[x * (K + 1) + 1].next;
                    while(next != n + 1) {
                        ui w = next;
                        assert(w < n);
                        next = nodes_list[x * n + w].next;
                        if(level_id[w] <= level) continue;
                        if(nodes_list[v * n + w].dist == j - 1) w_pre_edge++;
                        if(nodes_list[v * n + w].dist == j + 1) nodes_list[v * n + w].pre_edge++;
                        if(nodes_list[v * n + w].dist > j + 1&&is_in_q2[w] == false&&is_in_q1[w] == false) {
                            if(nodes_list[v * n + w].dist < n + 1)delete_from_list(v,w);
                            q2[q2n++] = w;
                            is_in_q2[w] = true;
                        }
                    }
                    assert(w_pre_edge != 0);

                    if(add_to_list(v,x,j,w_pre_edge) == false) {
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

        delete[] vis;
        delete[] que;
        delete[] upper_degree;
        delete[] q1;
        delete[] q2;
        delete[] is_in_q1;
        delete[] is_in_q2;
        return;
    }

    void add_vertex_in_order(ui u,ui level){
        if(u >= n) {
            printf("Error: Invalid vertex index in add_vertex: u=%u\n", u);
            return;
        }
        if(level_id[u] != level) {
            printf("Error: Add a vertex not in its deleted level in add_vertex: u=%u, level_id=%u\n", u, level_id[u]);
            return;
        }
        level_id[u] = n + 1;
        ui *vis = new ui[n];
        ui *que = new ui[n];
        ui *upper_degree = new ui[n];
        ui *q1 = new ui[n];
        ui *q2 = new ui[n];
        bool *is_in_q1 = new bool[n];
        bool *is_in_q2 = new bool[n];
        for(ui i = 0; i < n; i++) {
            vis[i] = n + 1;
        }
        ui next = heads_list[u * (K + 1) + 1].next;
        vector<ui> to_delete;
        while(next != n + 1) {
            ui v = next;
            assert(v < n);
            next = nodes_list[u * n + v].next;
            add_to_list(v,u,1,1);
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

        memset(is_in_q1, false, sizeof(bool) * n);
        memset(is_in_q2, false, sizeof(bool) * n);
        ui tail = 1;
        for(ui i = 0;i < K;i++){
            ui head = heads_list[u * (K + 1) + i].next;
            while(head != n + 1) {
                ui v = head;
                head = nodes_list[u * n + v].next;
                que[tail++] = v;
            }
        }

        for(ui i = 1;i < tail;i++) {
            ui v = que[i];

            assert(v < n);
            assert(level_id[v] > level);
            ui u_v_level = vis[v];
            if(vis[v] <= 0) continue;
            q1n = 0;
            q2n = 0;
            ui u_pre_edge = 0;
            ui next = heads_list[u * (K + 1) + 1].next;
            while(next != n + 1) {
                ui x = next;
                assert(x < n);
                next = nodes_list[u * n + x].next;
                if(level_id[x] <= level) continue;
                if(nodes_list[v * n + x].dist == u_v_level - 1)u_pre_edge++;
                if(nodes_list[v * n + x].dist == u_v_level + 1)nodes_list[v * n + x].pre_edge++;
                if(nodes_list[v * n + x].dist > u_v_level + 1&&is_in_q1[x] == false&&u_v_level + 1 <= K) {
                    if(nodes_list[v * n + x].dist < n + 1)delete_from_list(v,x);
                    q1[q1n++] = x;
                    is_in_q1[x] = true;
                }
            }
            if(u_pre_edge == 0) {
                cout << u << " " << v << " " << u_v_level << endl;
            }

            if(u_v_level > 1){
                assert(u_pre_edge != 0);

                if(add_to_list(v,u,u_v_level,u_pre_edge) == false) {
                    printf("Error: Invalid parameters in add_to_list place 2: u=%u, v=%u, dist=%u\n", u, v, u_v_level);
                }
            }

            if(u_v_level == K)continue;
            for(ui j = u_v_level + 1;j <= K;j++) {
                for(ui k = 0;k < q1n;k++){
                    ui x = q1[k];

                    ui w_pre_edge = 0;
                    ui next = heads_list[x * (K + 1) + 1].next;
                    while(next != n + 1) {
                        ui w = next;
                        assert(w < n);
                        next = nodes_list[x * n + w].next;
                        if(level_id[w] <= level) continue;
                        if(nodes_list[v * n + w].dist == j - 1) w_pre_edge++;
                        if(nodes_list[v * n + w].dist == j + 1) nodes_list[v * n + w].pre_edge++;
                        if(nodes_list[v * n + w].dist > j + 1&&is_in_q2[w] == false&&is_in_q1[w] == false) {
                            if(nodes_list[v * n + w].dist < n + 1)delete_from_list(v,w);
                            q2[q2n++] = w;
                            is_in_q2[w] = true;
                        }
                    }
                    assert(w_pre_edge != 0);

                    if(add_to_list(v,x,j,w_pre_edge) == false) {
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

        delete[] vis;
        delete[] que;
        delete[] upper_degree;
        delete[] q1;
        delete[] q2;
        delete[] is_in_q1;
        delete[] is_in_q2;
        return;
    }


    void delete_vertex(ui u,ui level){
        if(u >= n) {
            printf("Error: Invalid vertex index in delete_vertex: u=%u\n", u);
            return;
        }
        level_id[u] = level;
        vector<ui> neighbors;
        for(ui i = 1;i <= K;i++) {
            ui head_pos = u * (K + 1) + i;
            ui next = heads_list[head_pos].next;
            while(next != n + 1) {
                assert(next < n && neighbors.size() <= n);
                neighbors.push_back(next);
                next = nodes_list[u * n + next].next;
            }
        }

        ui *q1 = new ui[n]; //preserve the vertices to be delete in current level
        ui *q2 = new ui[n]; //preserve the vertices to be delete in next level
        ui *q3 = new ui[n]; //preserve the vertices to be determined the level
        ui *is_in_q2 = new ui[n];
        memset(is_in_q2, 0, sizeof(ui) * n);
        ui q1n ,q2n ,q3n;

        for(ui i = 0;i < neighbors.size();i++) {
            ui v = neighbors[i];
            assert(v < n);
            assert(nodes_list[v * n + u].dist != n + 1);
            if(level_id[v] <= level)continue;
            ui u_v_dist = nodes_list[v * n + u].dist;
            delete_from_list(v,u);
            if(u_v_dist == K)continue;
            q1n = q2n = q3n = 0;
            ui next = heads_list[u * (K + 1) + 1].next;
            while(next != n + 1) {
                ui x = next;
                assert(x < n);
                next = nodes_list[u * n + x].next;
                if(level_id[x] <= level) continue;
                if(x == v) continue;
                if(nodes_list[v * n + x].dist == n + 1) {
                    continue;
                }
                if(nodes_list[v * n + x].pre_edge == 0) {
                    printf("Error: Invalid pre_edge in delete_vertex: u=%u, v=%u, x=%u\n", u, v, x);
                    delete[] q1;
                    delete[] q2;
                    delete[] q3;
                    delete[] is_in_q2;
                    return;
                }
                if(nodes_list[v * n + x].dist == u_v_dist) continue;
                if(nodes_list[v * n + x].dist == u_v_dist + 1) nodes_list[v * n + x].pre_edge--;
                if(nodes_list[v * n + x].pre_edge == 0 && nodes_list[v * n + x].dist == u_v_dist + 1 && is_in_q2[x] == 0) {
                    q2[q2n++] = x;
                    is_in_q2[x] = 1;
                }
            }
            for(ui j = 0;j < q2n;j++) {
                q1[q1n++] = q2[j];
                is_in_q2[q2[j]] = 0;
            }
            q2n = 0;
            for(ui j = u_v_dist + 1;j <= K;j++) {
                for(ui k = 0;k < q1n;k++) {
                    ui x = q1[k];
                    ui next = heads_list[x * (K + 1) + 1].next;
                    while(next != n + 1) {
                        ui w = next;
                        assert(w < n);
                        next = nodes_list[x * n + w].next;
                        if(level_id[w] <= level) continue;
                        if(w == v&&w == u) continue;
                        if(nodes_list[v * n + w].dist == j + 1 && nodes_list[v * n + w].pre_edge) nodes_list[v * n + w].pre_edge--;
                        if(nodes_list[v * n + w].pre_edge == 0 && nodes_list[v * n + w].dist == j + 1 && is_in_q2[w] == 0) {
                            q2[q2n++] = w;
                            is_in_q2[w] = 1;
                        }
                    }
                    delete_from_list(v,x);
                }
                for(ui k = 0;k < q3n;k++) {
                    ui x = q3[k];

                    ui v_pre_edge = 0;
                    ui next = heads_list[x * (K + 1) + 1].next;
                    while(next != n + 1) {
                        ui w = next;

                        assert(w < n);
                        next = nodes_list[x * n + w].next;
                        if(level_id[w] <= level) continue;
                        if(nodes_list[v * n + w].dist == j - 1) v_pre_edge++;
                    }
                    if(v_pre_edge!=0) {
                        if(add_to_list(v,x,j,v_pre_edge) == false) {
                            printf("Error: Invalid parameters in add_to_list place 4: u=%u, v=%u, dist=%u\n", x, v, j);
                        }

                        q3[k] = q3[q3n - 1];
                        q3n--;
                        k--;
                    }
                }
                for(ui k = 0;k < q1n;k++) {
                    q3[q3n++] = q1[k];
                }
                for(ui k = 0;k < q2n;k++) {
                    q1[k] = q2[k];
                    assert(is_in_q2[q2[k]] == 1);
                    is_in_q2[q2[k]] = 0;
                }
                q1n = q2n;
                q2n = 0;
            }
        }
        delete[] q1;
        delete[] q2;
        delete[] q3;
        delete[] is_in_q2;
        return;
    }

    void printNodelist(ui u){
        if(u >= n) {
            printf("Error: Invalid vertex index in printNodelist: u=%u\n", u);
            return;
        }
        for(ui i = 0;i < n;i++) {
            ui pos = u * n + i;
            printf("u=%u, v=%u, dist=%u, pre_edge=%u, prev=%u, next=%u \n", u, i, nodes_list[pos].dist, nodes_list[pos].pre_edge, nodes_list[pos].prev, nodes_list[pos].next);
        }
    }

    bool check_matrix(const vector<ui> *edge,const bool *is_deleted){
        ui level_num[K + 1];
        //以下的for循环主要检查kdn矩阵的基本结构信息以及链表信息
        for(ui i = 0; i < n; i++) {
            if(is_deleted[i] == true) continue;
            for(ui j = 0; j <= K; j++) level_num[j] = 0;
            if(nodes_list[i * n + i].dist != 0) {
                printf("错误: 顶点%u到自身的距离应为0,但实际是%u\n",
                    i, nodes_list[i * n + i].dist);
                return false;
            }
            for(ui j = 0; j < n; j++) {
                if(i == j) continue;

                if(is_deleted[j] == true) continue;
                if(nodes_list[i * n + j].dist != nodes_list[j * n + i].dist) {
                    printf("错误: 顶点%u到顶点%u的距离不对称\n", i, j);
                    printf("  i到j的距离: %u\n", nodes_list[i * n + j].dist);
                    printf("  j到i的距离: %u\n", nodes_list[j * n + i].dist);
                    return false;
                }
                if(nodes_list[i * n + j].dist <= K)level_num[nodes_list[i * n + j].dist]++;
            }
            for(ui j = 1;j <= K;j++) {
                if(level_num[j] != heads_list[i * (K + 1) + j].num) {
                    printf("错误: 顶点%u的第%u层级节点数不一致\n", i, j);
                    printf("  矩阵中记录的节点数: %u\n", level_num[j]);
                    printf("  实际的节点数: %u\n", heads_list[i * (K + 1) + j].num);

                    printf("  矩阵中第%u层的顶点: ", j);
                    for(ui k = 0;k < n;k++) {
                        if(nodes_list[i * n + k].dist == j) {
                            printf("%u ",  k);
                        }
                    }
                    printf("\n");
                    printf("  实际第%u层的顶点: ", j);
                    ui next = heads_list[i * (K + 1) + j].next;
                    while(next != n + 1) {
                        printf("%u ", next);
                        assert(next < n);
                        next = nodes_list[i * n + next].next;
                    }
                    printf("\n");

                    return false;
                }
            }

            for(ui j = 0;j <= K;j++) {
                ui head_pos = i * (K + 1) + j;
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
                        next = nodes_list[i * n + v].next;
                        if(is_deleted[v] == true) {
                            continue;
                        }
                        if(nodes_list[i * n + v].dist != j) {
                            printf("错误: 顶点%u的第%u层邻居链表不一致\n", i, j);
                            printf("  矩阵中记录的距离: %u\n", nodes_list[i * n + v].dist);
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
        ui *vis = new ui[n];
        ui *que = new ui[n];
        ui *upper_degree = new ui[n];
        ui head,tail;

        for(ui i = 0;i < n;i++){
            if(is_deleted[i] == true) continue;
            for(ui j = 0;j < n;j++){
                vis[j] = n + 1;
                upper_degree[j] = 0;
            }
            head = tail = 0;
            que[tail++] = i;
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

                        que[tail++] = v;
                        upper_degree[v]++;
                    }
                }
            }
            assert(tail <= n);
            for(ui j = 1;j < tail;j++) {
                ui v = que[j];
                assert(v < n && v != i && is_deleted[v] == false);
                if(nodes_list[i * n + v].dist != vis[v]) {
                    printf("错误: 顶点%u到顶点%u的距离不一致\n", i, v);
                    printf("  矩阵中记录的距离: %u\n", nodes_list[i * n + v].dist);
                    printf("  实际的距离: %u\n", vis[v]);
                    delete[] vis;
                    delete[] que;
                    delete[] upper_degree;
                    return false;
                }
                if(nodes_list[i * n + v].pre_edge != upper_degree[v]) {
                    printf("错误: 顶点%u到顶点%u的pre_edge不一致\n", i, v);
                    printf("  矩阵中记录的pre_edge: %u\n", nodes_list[i * n + v].pre_edge);
                    printf("  实际的pre_edge: %u\n", upper_degree[v]);
                    delete[] vis;
                    delete[] que;
                    delete[] upper_degree;
                    return false;
                }
            }
        }
        delete[] vis;
        delete[] que;
        delete[] upper_degree;
        return true;
    }

};


#endif // _KDN_H_