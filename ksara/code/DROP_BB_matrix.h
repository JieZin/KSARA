#ifndef _DROP_BB_MATRIX_
#define _DROP_BB_MATRIX_




#include "Utility.h"
#include "Timer.h"
#include <sys/stat.h>
#include <algorithm>

class DROP_BB_matrix{
private:
    long long origin_n;
    long long origin_m;

    long long n;
    long long m;
    char *matrix;
    long long matrix_size;
    char *kmatrix;
    std::string fileName;
    std::string output_file;
    ui *degree;
    ui *kdegree; //num of vertices in distance k
    ui K;
    ui *best_solution;
    ui best_solution_size;

    ui *SR;
    ui *SR_rid;
    ui *level_id;
    ui *vis;


    //ui *neighbors;
    //ui *nonneighbors;
    ui *que;
    std::queue<ui> Qv;
    std::vector<std::pair<ui, ui> > edge_list;
    ui *edges;
    ept *pstart;
    ept *pend;

    
    long long time_limit_us; // 以us为单位
    bool time_out;

    bool cmp(ui a,ui b){
        return degree[a] < degree[b];
    }

public:
    
    DROP_BB_matrix(long long n,long long m,const char* filename,const std::string &_result_dir,const int k, double time_limit_seconds = (double)3600.0) {
        // 初始化所有成员指针为 nullptr
        matrix = nullptr;
        kmatrix = nullptr;
        best_solution = nullptr;
        SR = nullptr;
        SR_rid = nullptr;
        level_id = nullptr;
        vis = nullptr;
        //neighbors = nullptr;
        //nonneighbors = nullptr;
        que = nullptr;
        edges = nullptr;
        pstart = nullptr;
        pend = nullptr;
        degree = nullptr;
        kdegree = nullptr;
        
        matrix_size = 0;
        
        // 设置其他参数
        fileName = std::string(filename);
        output_file = _result_dir;
        K = k;
        origin_m = m;
        origin_n = n;
        time_limit_us = (long long)(time_limit_seconds * 1000000.0);
        time_out = false;
        best_solution_size = 0;
    }

    ~DROP_BB_matrix() {
        // 释放所有动态分配的内存
       
        if (matrix != nullptr) delete[] matrix;
        
        if (kmatrix != nullptr) delete[] kmatrix;
        if (best_solution != nullptr) delete[] best_solution;
        if (SR != nullptr) delete[] SR;
        if (SR_rid != nullptr) delete[] SR_rid;
        if (level_id != nullptr) delete[] level_id;
        if (vis != nullptr) delete[] vis;
        //if (neighbors != nullptr) delete[] neighbors;
        
        //if (nonneighbors != nullptr) delete[] nonneighbors;
        
        if (que != nullptr) delete[] que;
        if (edges != nullptr) delete[] edges;
        
        if (pstart != nullptr) delete[] pstart;
        
        if (pend != nullptr) delete[] pend;
        if (degree != nullptr) delete[] degree;
        if (kdegree != nullptr) delete[] kdegree;
        
    }

    void allocateMemory(ui n, ept m) {
        if(n <= 0 || m <= 0) return ;
        matrix_size = (long long)n * n;
        matrix = new char[matrix_size];
        kmatrix = new char[matrix_size];

        degree = new ui[n];
        kdegree = new ui[n];
        best_solution = new ui[n];
        best_solution_size = 0;
        SR = new ui[n];
        SR_rid = new ui[n];
        level_id = new ui[n];
        //neighbors = new ui[n];
        //nonneighbors = new ui[n];
        vis = new ui[n];
        edges = new ui[m*2];
        pstart = new ept[n+1];
        pend = new ept[n+1];
        que = new ui[n+1];

    }
    
    void init_solution(ui solution_size, ui *solution) {
        best_solution_size = solution_size;
        for(ui i = 0; i < solution_size; i++) {
            best_solution[i] = solution[i];
        }
    }

    void loadgraph(ui *ids,ui *rid,ui id_n,std::vector<std::pair<ui, ui> > &vp){
        n = id_n;
        m = vp.size();
        for(ui i = 0;i < n;i++){
            degree[i] = 0;
        }
        for(ui i = 0;i < m;i++){
            ui u = vp[i].first;
            ui v = vp[i].second;
            assert(rid[u] >= 0 && rid[u] < n);
            assert(rid[u] >= 0 && rid[u] < n);
            assert(u > v);
            ++degree[rid[u]];
            ++degree[rid[v]];
        }
        pstart[0] = pend[0] = 0;
        for(ui i = 1; i < n; i++) {
            pstart[i] = pstart[i-1] + degree[i-1];
            pend[i] = pstart[i];
        }
        for(ui i = 0; i < m; i++){
            ui u = vp[i].first;
            ui v = vp[i].second;
            edges[pend[rid[u]]++] = rid[v];
            edges[pend[rid[v]]++] = rid[u];
            assert(pend[rid[u]] <= pstart[rid[u]]+degree[rid[u]]);
            assert(pend[rid[v]] <= pstart[rid[v]]+degree[rid[v]]);
        }

        for (ui i = 0; i < n; i++){
            assert(pend[i] == pstart[i] + degree[i]);
            SR[i] = i;
            SR_rid[i] = i;
        }
    }
    

    void check_solution(ui *solution, ui size) {
        for(ui i = 0; i < size; i++) {
            ui u = solution[i];
            assert(u >= 0 && u < n);
            for(ui j = i + 1; j < size; j++) {
                ui v = solution[j];
                assert(v >= 0 && v < n);
                assert(matrix[u*n + v]);
            }
        }
    }

    void kClub(Timer &_timer) {
        ui R_end = n, S_end = 1;
        time_out = false;
        BB_search(S_end, R_end, 1 ,_timer);
    }

    /*
        @param u: vertex 
        @param u_n: neighbors of u extracted
        @param neighborsize: size of neighbors
    */
    /*
        @param u:index in SR
        @param S_end: the end of S
        @param R_end: the end of R
    */
    bool find_k_neighbors(ui u,ui S_end,ui R_end) {
        for(ui i = 0; i < R_end; i++) {
            vis[i] = n + 1;
        }
        ui head = 0;
        ui tail = 0;

        kdegree[SR[u]] = 0;
        assert( u >= 0 && u < R_end);
        que[tail++]=u;
        vis[u] = 0;
        
        while(head<tail){
            assert(head < n&&tail < n+1);
            ui v = que[head++];
            
            for(ept i = pstart[SR[v]]; i < pend[SR[v]]; i++) {
                
                ui w = edges[i];
                ui w_rid = SR_rid[w];
                if(vis[w_rid] == n + 1 && w_rid < R_end && w_rid >= 0) {
                    vis[w_rid] = vis[v] + 1;
                    assert(w_rid >= 0 );
                    assert( w_rid < R_end);
                    que[tail++]=w_rid;
                    assert(head < n&&tail < n+1);
                    if(vis[w_rid] <= K){
                        kdegree[SR[u]]++;
                        assert(kdegree[SR[u]] <= R_end - 1);
                    }
                }
            }
        }
        for(int i = 0; i < S_end; i++) {
            
            if(vis[i] > K){
                return false;//in S pair shortest path > K
            }
        }
        
        return true;
    }

    

    bool update_kmatrix(ui S_end,ui R_end) {
        assert(R_end <= n&&S_end >= 0);
        bool is_legal = true;

        for(ui i = 0;i < R_end;i++){
            if(!find_k_neighbors(i,S_end,R_end) && i < S_end){
                is_legal = false;
            }
        }
        return is_legal;
    }


    void remove_u(ui u,ui &S_end,ui &R_end,ui level){
        ui u_rid = SR_rid[u];
        assert(u_rid >= S_end && u_rid < R_end);
        swap_pos(u_rid, R_end-1);
        --R_end;
        level_id[u] = level;
        char *t_matrix = matrix + u*n;
        for(ui i=0;i<R_end;i++)if(t_matrix[SR[i]]) {
            --degree[SR[i]];
        }
    }

    void restore_u_to_R(ui u,ui &S_end,ui &R_end){
        assert(SR_rid[u] >= R_end && SR_rid[u] < n);
        for(ui i = 0; i < R_end; i++) {
            if(matrix[u*n + SR[i]]) {
                ++degree[SR[i]];
            }
        }
        swap_pos(R_end,SR_rid[u]);
        ++R_end;
    }

    void add_u_to_S(ui u,ui &S_end,ui &R_end,ui level){
        assert(SR_rid[u] < R_end && SR_rid[u] >= S_end);
        swap_pos(S_end,SR_rid[u]);
        ++S_end;
    }

    void move_u_to_R(ui u,ui &S_end,ui &R_end){
        assert(SR_rid[u] >= 0 && SR_rid[u] < S_end);
        swap_pos(S_end-1,SR_rid[u]);
        --S_end;
    }

    bool is_kclub(ui R_end){
        bool is_club = true;
        for(ui i = 0; i < R_end; i++) {
            if(kdegree[SR[i]] < R_end - 1) {
                is_club = false;
                break;
            }
        }
        return is_club;
    }

    void BB_search(ui S_end, ui R_end, ui level,Timer &_timer) {
#ifndef NDEBUG
        //printf("BB_search %d %d %d\n",S_end,R_end,level);
#endif
        if (_timer.elapsed() > time_limit_us) {
            time_out = true;
            return;
        }
        if(R_end <= best_solution_size) return;
        if(!update_kmatrix(S_end,R_end)) {
#ifndef NDEBUG
            //printf("return for illegal\n");
#endif
            return;
        }
        if(is_kclub(R_end)) {
            if(R_end > best_solution_size) {
                best_solution_size = R_end;
                for(ui i = 0; i < R_end; i++) {
                    best_solution[i] = SR[i];
                }
                printf("Find a kclub with size %d\n",best_solution_size);
                return;
            }
            return;
        }
        ui u = choose_branch_vertex_based_on_DROP(S_end, R_end);
        if(kdegree[u] == R_end - 1) {
            for(ui i = 0;i<n;i++)vis[i] = 0;
            for(ui i = 0;i<R_end;i++){
                if(vis[SR[i]]){
                    printf("duplicate %u ! \n",SR[i]);
                }
                vis[SR[i]] = 1;
            }
            for(ui i = S_end ;i < R_end;i++){
                if(kdegree[SR[i]] < R_end-1){
                    printf("wrong choose branch vertex %u %u \n",SR[i],kdegree[SR[i]]);
                }
            }
            for(ui i = 0;i<R_end;i++){
                printf("%u ",kdegree[SR[i]]);
            }
            printf("%lld ",n);
            printf("\n u is a kclub vertex,R_end = %u . %u \n ", R_end , SR[0]);
            exit(1);
        }
        remove_u(u, S_end, R_end, level);

        BB_search(S_end, R_end, level + 1,_timer);
        restore_u_to_R(u, S_end, R_end);

        add_u_to_S(u, S_end, R_end, level);
        BB_search(S_end, R_end, level + 1,_timer);
        move_u_to_R(u, S_end, R_end);
    }


    //return the matrix index vertex selected to branch
    ui choose_branch_vertex_based_on_DROP(ui S_end, ui R_end) {
        ui u = n;
        ui min_kdegree = n + 1;
        ui min_degree = n + 1;
        assert(S_end < R_end&&R_end <= n&&S_end >= 0);
        for(ui i = S_end; i < R_end; i++) {
            ui v = SR[i];
            assert(kdegree[v]<=R_end-1);
            if(kdegree[v] < min_kdegree || (kdegree[v] == min_kdegree && degree[v] < min_degree)) {
                min_degree = degree[v];
                min_kdegree = kdegree[v];
                u = v;
            }
        }
        assert(u < n);
        return u;
    }

    void swap_pos(ui pos1, ui pos2) {
        if (pos1 == pos2) return;  // 避免自身交换
        
        // 交换SR数组中的元素
        ui temp = SR[pos1];
        SR[pos1] = SR[pos2];
        SR[pos2] = temp;
        
        // 更新SR_rid数组
        SR_rid[SR[pos1]] = pos1;
        SR_rid[SR[pos2]] = pos2;
    }

    void print_solution(Timer &timer) {
        printf("fileName: %s\n", fileName.c_str());
        printf("The size of the found maximum k-club is %d\n", best_solution_size);
        printf("Search %s after %.2f seconds\n", 
            time_out ? "terminated due to time limit" : "completed", 
            timer.elapsed() / 1000000.0);
        printf("The vertices in the maximum k-club are:\n");
        for(ui i = 0; i < best_solution_size; i++) {
            printf("%d ", best_solution[i]);
        }
        printf("\n");
        // 打开文件
        FILE *fp = fopen(output_file.c_str(), "a");
        if (fp == NULL) {
            printf("Error: Cannot open file %s for writing\n", output_file.c_str());
            return;
        }
        fprintf(fp, "kclub_size: %d\n", best_solution_size);
        fprintf(fp, "exact_solution: %s\n", time_out ? "false" : "true");
        fprintf(fp, "BnB time_used: %.2f\n", timer.elapsed() / 1000000.0);
        fclose(fp);
        
    }

    ui get_best_solution_size() {
        return best_solution_size;
    }
};

#endif