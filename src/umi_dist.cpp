#include "umi_dist.h"
#include "edit.h"
#include <unordered_map>
#include <array>
#include <mutex>
#include <RcppParallel.h>

// [[Rcpp::depends(RcppParallel)]]

static std::unordered_map<int,int> UMI_NS_MAP;
static std::vector<int> UMI_CORRES;
static const int none = -100;
static std::unordered_map<std::string, std::vector<int>> ISO_SITES_CACHE;
// 保护 UMI_NS_MAP 的互斥锁，确保多线程读写安全
static std::mutex UMI_NS_MAP_MUTEX;

// ##### isoform cluster #####
std::vector<std::string> flatten(std::vector<std::vector<std::string> > const &vec){
  size_t total = 0;
  for (const auto& v : vec) total += v.size();

  std::vector<std::string> flattened;
  flattened.reserve(total);
  for (const auto& v : vec) {
    flattened.insert(flattened.end(), v.begin(), v.end());
  }
  return flattened;
}


std::vector<std::string> str_split(std::string s, std::string split){
  std::vector<std::string> out;
  if (split.empty()) {
    out.push_back(s);
    return out;
  }

  // 预计分隔次数以便reserve
  size_t cnt = 0, searchPos = 0, pos = 0;
  while ((pos = s.find(split, searchPos)) != std::string::npos) {
    ++cnt;
    searchPos = pos + split.size();
  }
  out.reserve(cnt + 1);

  size_t start = 0;
  while ((pos = s.find(split, start)) != std::string::npos) {
    out.emplace_back(s.substr(start, pos - start));
    start = pos + split.size();
  }
  // 末尾段（与原实现一致：不保留末尾空段）
  if (start < s.size()) {
    out.emplace_back(s.substr(start));
  }

  return out;
}

// [[Rcpp::export]]
std::vector<int> isoform2sites(std::string iso,
                                      const std::string split,
                                      const std::string sep){
  // 缓存命中则直接返回
  auto it = ISO_SITES_CACHE.find(iso);
  if (it != ISO_SITES_CACHE.end()) {
    return it->second;
  }

  // 解析：exons -> bins -> flatten -> stod
  std::vector<std::string> exons = str_split(iso, split);

  std::vector<std::vector<std::string> > bins;
  bins.reserve(exons.size());
  int len = exons.size();
  for(int i = 0;i < len;i++){
    bins.push_back(str_split(exons[i], sep));
  }
  std::vector<std::string> sites_chr = flatten(bins);

  std::vector<int> sites_int;
  sites_int.reserve(sites_chr.size());
  transform(sites_chr.begin(), sites_chr.end(), back_inserter(sites_int),
            [](const std::string& str) { return static_cast<int>(std::stod(str)); });

  // 写入缓存
  ISO_SITES_CACHE.emplace(iso, sites_int);
  return sites_int;
}


int iso_len(std::vector<int> sites){
  int sites_size = sites.size();

  if(sites_size % 2 > 0){
    cout << "the length of sites should be an even" << endl;
    exit(1);
  }
  int len = 0;
  for(int i = 0;i < sites_size/2;i++){
    int sites_s = sites[i*2];
    int sites_e = sites[i*2 + 1];

    len= len+sites_e-sites_s+1;
  }
  return(len);
}


int bin2_intersect(int a_start,int a_end,
                          int b_start,int b_end){
  int len = 0;
  if(a_start <= b_end && a_end >= b_start){
    len = min({a_end,b_end})-max({a_start,b_start}) + 1;
  }
  return(len);
}

// [[Rcpp::export]]
std::vector<int> sites_chop(std::vector<int> sites, int start,int end){
  int sites_size = sites.size();

  if(sites_size % 2 > 0){
    cout << "the length of sites should be an even" << endl;
    exit(1);
  }

  std::vector<int> chop;
  chop.reserve(sites_size);
  for(int i = 0;i < sites_size/2;i++){
    int sites_s = sites[i*2];
    int sites_e = sites[i*2 + 1];
    if(sites_e <= start || sites_s >= end){
      continue;
    } else {
      chop.push_back(max({sites_s,start}));
      chop.push_back(min({sites_e,end}));
    }
  }
  return(chop);
}

// 纯函数版本：基于预计算 sites 计算 iso 中段距离，避免在并行中访问全局缓存
static int iso2_mid_dist_from_sites(const std::vector<int>& sites_a,
                                    const std::vector<int>& sites_b){
  if (sites_a.empty() || sites_b.empty()) return -1;

  int a_size = sites_a.size();
  int b_size = sites_b.size();

  int start = std::max(sites_a[0], sites_b[0]);
  int end = std::min(sites_a[a_size - 1], sites_b[b_size - 1]);

  if(start >= end){
    return(-1);
  }

  std::vector<int> chop_a = sites_chop(sites_a, start, end);
  std::vector<int> chop_b = sites_chop(sites_b, start, end);

  int chop_a_size = chop_a.size();
  int chop_b_size = chop_b.size();

  int intersect = 0;
  int next_start = 0;
  for(int i =0;i < chop_a_size/2;i++){
    int j = next_start;
    bool flag = false;

    while(j < chop_b_size/2){
      int a_start = chop_a[2*i];
      int a_end = chop_a[2*i + 1];
      int b_start = chop_b[2*j];
      int b_end = chop_b[2*j + 1];

      int inter = bin2_intersect(a_start,a_end,b_start,b_end);

      if(inter > 0){
        if(!flag){
          next_start = j;
          flag = true;
        }
        intersect += inter;
      }
      else{
        if(flag){
          break;
        }
      }
      j++;
    }
  }

  int dis = iso_len(chop_a) + iso_len(chop_b) - 2*intersect;
  return(dis);
}

// [[Rcpp::export]]
int iso2_mid_dist(std::string a,std::string b,
                    const std::string split,
                    const std::string sep){
  if(a == b){
    return(0);
  }
  std::vector<int> sites_a = isoform2sites(a, split,sep);
  std::vector<int> sites_b = isoform2sites(b, split,sep);

  int a_size = sites_a.size();
  int b_size = sites_b.size();

  int start = max({sites_a[0],sites_b[0]});
  int end = min({sites_a[a_size - 1],sites_b[b_size - 1]});

  if(start >= end){
    return(-1);
  }

  std::vector<int> chop_a = sites_chop(sites_a, start, end);
  std::vector<int> chop_b = sites_chop(sites_b, start, end);

  int chop_a_size = chop_a.size();
  int chop_b_size = chop_b.size();

  int intersect = 0;
  int next_start = 0;
  for(int i =0;i < chop_a_size/2;i++){
    int j = next_start;
    bool flag = false;

    while(j < chop_b_size/2){
      int a_start = chop_a[2*i];
      int a_end = chop_a[2*i + 1];
      int b_start = chop_b[2*j];
      int b_end = chop_b[2*j + 1];

      int inter = bin2_intersect(a_start,a_end,b_start,b_end);

      if(inter > 0){
        if(!flag){
          next_start = j;
          flag = true;
        }
        intersect += inter;
      }
      else{
        if(flag){
          break;
        }
      }
      j++;
    }
  }

  int dis = iso_len(chop_a) + iso_len(chop_b) - 2*intersect;
  return(dis);
}

// 并行版 iso_mid_dist（内部使用，不改变对外接口行为）：按 i 分块并行计算，再按原顺序合并
static NumericMatrix iso_mid_dist_parallel(std::vector<std::string> iso_set,
                           int thresh,
                           std::string split,std::string sep){
  int iso_size = (int)iso_set.size();
  if (iso_size == 0) {
    NumericMatrix empty(0,2);
    return empty;
  }

  // 预计算所有 iso 的 sites，避免在并行阶段访问全局 ISO_SITES_CACHE
  std::vector<std::vector<int>> sites(iso_size);
  for (int i = 0; i < iso_size; ++i) {
    sites[i] = isoform2sites(iso_set[i], split, sep);
  }

  // 每个 i 的结果容器（保持 j 升序，且含 i==j）
  std::vector<std::vector<std::pair<int,int>>> per_i(iso_size);

  struct IsoDistWorker : RcppParallel::Worker {
    const std::vector<std::vector<int>>& sites;
    int iso_size;
    int thresh;
    std::vector<std::vector<std::pair<int,int>>>& per_i;

    IsoDistWorker(const std::vector<std::vector<int>>& sites_,
                  int iso_size_, int thresh_,
                  std::vector<std::vector<std::pair<int,int>>>& per_i_)
      : sites(sites_), iso_size(iso_size_), thresh(thresh_), per_i(per_i_) {}

    void operator()(std::size_t begin, std::size_t end) {
      for (std::size_t i = begin; i < end; ++i) {
        auto& out = per_i[(int)i];
        out.reserve(iso_size - (int)i);
        for (int j = (int)i; j < iso_size; ++j) {
          if (i == (std::size_t)j) {
            out.emplace_back((int)i,(int)j);
          } else {
            int dis = iso2_mid_dist_from_sites(sites[(int)i], sites[j]);
            if (dis >= 0 && dis <= thresh) {
              out.emplace_back((int)i,(int)j);
            }
          }
        }
      }
    }
  };

  IsoDistWorker worker(sites, iso_size, thresh, per_i);
  RcppParallel::parallelFor((std::size_t)0, (std::size_t)iso_size, worker);

  // 汇总并构造输出矩阵（保持与原始 iso_mid_dist 完全一致的顺序）
  size_t total = 0;
  for (int i = 0; i < iso_size; ++i) total += per_i[i].size();
  NumericMatrix iso_dis((int)total, 2);
  int id = 0;
  for (int i = 0; i < iso_size; ++i) {
    for (const auto& pr : per_i[i]) {
      iso_dis(id,0) = pr.first;
      iso_dis(id,1) = pr.second;
      ++id;
    }
  }
  return iso_dis;
}

NumericMatrix iso_mid_dist(std::vector<std::string> iso_set,
                           int thresh,
                           std::string split,std::string sep){
  int iso_size = iso_set.size();

  NumericMatrix iso_dis ((iso_size+1)*iso_size/2,2);
  int id = 0;

  for(int i = 0;i < iso_size;i++){
    for(int j = i;j < iso_size;j++){
      if(i == j){
        iso_dis(id,0) = i;
        iso_dis(id,1) = j;
        id = id + 1;
      }
      else{
        int dis = iso2_mid_dist(iso_set[i],iso_set[j],
                           split,sep);
        //cout << i << "-" << j<<":" << dis << endl;
        if(dis >=0 && dis <= thresh){
          iso_dis(id,0) = i;
          iso_dis(id,1) = j;
          id = id+ 1;
        }
      }
    }
  }
  return(iso_dis(Range(0,id-1),_));
}

// [[Rcpp::export]]
NumericVector iso2_mid_diff(std::string a,std::string b,
                            const int end_bias,
                 const std::string split,
                 const std::string sep){
  NumericVector out(2);
  if(a == b){
    out = {0,1};
    return(out);
  }
  std::vector<int> sites_a = isoform2sites(a, split,sep);
  std::vector<int> sites_b = isoform2sites(b, split,sep);

  int a_size = sites_a.size();
  int start = sites_a[0];
  int end = sites_a[a_size - 1];

  std::vector<int> chop_b = sites_chop(sites_b, start, end);

  int b_size = chop_b.size();

  if(b_size == 0){
    out = {-1,-1};
    return(out);
  }

  if(start <= chop_b[0] && start >= chop_b[0]-end_bias &&
    chop_b[0] <= sites_a[1]){
    start = chop_b[0];
  }
  if(end >= chop_b[b_size - 1] && end <= chop_b[b_size - 1]+end_bias &&
     chop_b[b_size - 1] >= sites_a[a_size - 2]){
    end = chop_b[b_size - 1];
  }

  if(start >= end){
    out = {-1,-1};
    return(out);
  }


  //Rcout << start << " " << end << endl;

  std::vector<int> chop_a = sites_chop(sites_a, start, end);

  int chop_a_size = chop_a.size();
  int chop_b_size = chop_b.size();

  /*
  for (int i = 0; i < chop_a_size; ++i) {
    Rcpp::Rcout << chop_a[i] << " ";
  }
  Rcout<< endl;
  for (int i = 0; i < chop_b_size; ++i) {
    Rcpp::Rcout << chop_b[i] << " ";
  }
  Rcout<< endl;
   */

  int intersect = 0;
  int next_start = 0;
  for(int i =0;i < chop_a_size/2;i++){
    int j = next_start;
    bool flag = false;

    while(j < chop_b_size/2){
      int a_start = chop_a[2*i];
      int a_end = chop_a[2*i + 1];
      int b_start = chop_b[2*j];
      int b_end = chop_b[2*j + 1];

      int inter = bin2_intersect(a_start,a_end,b_start,b_end);

      if(inter > 0){
        if(!flag){
          next_start = j;
          flag = true;
        }
        intersect += inter;
      }
      else{
        if(flag){
          break;
        }
      }
      j++;
    }
  }

  // cout << iso_len(chop_a) << " " << iso_len(chop_b) << " " << intersect << endl;

  double dis = iso_len(chop_a) + iso_len(chop_b) - 2*intersect;
  double ratio = double(intersect)/double(iso_len(sites_b));

  out = {dis,ratio};
  return(out);
}

// [[Rcpp::export]]
NumericMatrix isoset_mid_diff(std::vector<std::string> iso_set1,
                              std::vector<std::string> iso_set2,
                              const int thresh,
                              const double overlap_thresh,
                              const int end_bias,
                              std::string split,
                              std::string sep){
  int iso1_size = iso_set1.size();
  int iso2_size = iso_set2.size();

  NumericMatrix iso_dis (iso1_size*iso2_size,4);
  int id = 0;

  for(int i = 0;i < iso1_size;i++){
    for(int j = 0;j < iso2_size;j++){
      NumericVector out = iso2_mid_diff(iso_set1[i],iso_set2[j],end_bias,
                               split,sep);
      int dis = out[0];
      double ratio = out[1];
        //cout << i << "-" << j<<":" << dis << endl;
      if(dis >=0 && dis <= thresh && ratio >= overlap_thresh){
        iso_dis(id,0) = double(i);
        iso_dis(id,1) = double(j);
        iso_dis(id,2) = double(dis);
        iso_dis(id,3) = double(ratio);
        id = id+ 1;
      }
    }
  }
  if(id == 0){
    iso_dis(id,0) = -1;
    id = 1;
  }
  return(iso_dis(Range(0,id-1),_));
}


// ##### UMI distance #####
// ### needleman ###
int needle(std::string A,std::string B,
                        int match_score,
                        int mismatch_score,
                        int gap_score){
  int n = A.size();
  int m = B.size();

  // 使用两行滚动数组，保持逻辑与结果一致，内存占用降为 O(m)
  std::vector<int> prev(m + 1), curr(m + 1);

  // 初始化首行：dp[0][j] = j * gap_score
  for (int j = 0; j <= m; ++j) prev[j] = j * gap_score;

  // 行迭代
  for (int i = 1; i <= n; ++i) {
    // 首列：dp[i][0] = i * gap_score
    curr[0] = i * gap_score;
    for (int j = 1; j <= m; ++j) {
      int S = (A[i-1] == B[j-1]) ? match_score : mismatch_score;
      int diag = prev[j - 1] + S;
      int up   = prev[j] + gap_score;
      int left = curr[j - 1] + gap_score;
      curr[j] = max({diag, up, left});
    }
    prev.swap(curr);
  }

  return prev[m];
}

// ### edit distance ###
int minEditDis(std::string seq1, std::string seq2, int k) {
  std::vector<std::string> seq1_kmer = kmer(seq1, k,1);
  std::vector<std::string> seq2_kmer = kmer(seq2, k,1);

  int kmer_size = seq1_kmer.size();

  int edit = seq1.size();
  for(int i = 0;i < kmer_size;i++){
    for(int j = 0;j < kmer_size;j++){
      int dis = editDist(seq1_kmer[i],seq2_kmer[j]);
      if(edit > dis){
        edit = dis;
      }
      if(dis == 0){
        break;
      }
    }
  }
  return(edit);
}


// ### index ###
int pair2id(int x, int y){
  int m = max({x,y});
  int n = min({x,y});
  int loc = (m+1)*m/2;
  int id = loc+n;
  return(id);
}

List index(std::vector<std::string> data, std::vector<std::string> uniq){
  int uniq_size = uniq.size();
  int data_size = data.size();

  // 使用哈希索引一次性扫描 data，保持下标递增顺序
  std::unordered_map<std::string, std::vector<int>> idx;
  idx.reserve(static_cast<size_t>(data_size) * 2);

  for (int j = 0; j < data_size; ++j) {
    idx[data[j]].push_back(j);
  }

  List L;
  for (int i = 0; i < uniq_size; ++i) {
    auto it = idx.find(uniq[i]);
    if (it != idx.end()) {
      L.push_back(it->second);
    } else {
      std::vector<int> empty;
      L.push_back(empty);
    }
  }

  return L;
}

std::vector<std::string> vec_extract(std::vector<std::string> data, std::vector<int> index){
  int len = index.size();

  std::vector<std::string> extract;
  extract.reserve(len);
  for(int i = 0;i < len;i++){
    extract.push_back(data[index[i]]);
  }

  return(extract);
}


std::vector<std::vector<int> > umi_needle(std::vector<std::string> umi, std::vector<int> count,
                                std::vector<int> umi_id1, std::vector<int> umi_id2,
                                int thresh) {
  int umi_set1_size = umi_id1.size();
  int umi_set2_size = umi_id2.size();

  std::vector<std::vector<int> > umi_ns;

  for (int i = 0; i < umi_set1_size; i++) {
    for (int j = 0; j < umi_set2_size; j++) {
      int key = pair2id(UMI_CORRES[umi_id1[i]], UMI_CORRES[umi_id2[j]]);
      int ns = none;
      // 线程安全读取缓存
      {
        std::lock_guard<std::mutex> lock(UMI_NS_MAP_MUTEX);
        auto it = UMI_NS_MAP.find(key);
        if (it != UMI_NS_MAP.end()) {
          ns = it->second;
        }
      }
      if (ns == none) {
        // 计算得分，不在锁内执行，避免长时间阻塞
        ns = needle(umi[umi_id1[i]], umi[umi_id2[j]]);
        // 回写缓存
        std::lock_guard<std::mutex> lock(UMI_NS_MAP_MUTEX);
        UMI_NS_MAP[key] = ns;
      }
      if (ns >= thresh) {
        int score = 1;
        if (umi_id1[i] == umi_id2[j]) {
          score = count[umi_id1[i]] * (count[umi_id1[i]] - 1) / 2;
        } else {
          score = count[umi_id1[i]] * count[umi_id2[j]];
        }
        std::vector<int> sub_ns = { umi_id1[i], umi_id2[j], ns, score };
        umi_ns.push_back(sub_ns);
      }
    }
  }
  return (umi_ns);
}

std::vector<std::vector<int> > umi_edit(std::vector<std::string> umi,
                                std::vector<int> umi_id1, std::vector<int> umi_id2,
                                int thresh, int k) {
  int umi_set1_size = umi_id1.size();
  int umi_set2_size = umi_id2.size();

  std::vector<std::vector<int> > umi_ns;

  for (int i = 0; i < umi_set1_size; i++) {
    for (int j = 0; j < umi_set2_size; j++) {
      int key = pair2id(UMI_CORRES[umi_id1[i]], UMI_CORRES[umi_id2[j]]);
      int ns = none;
      // 线程安全读取缓存
      {
        std::lock_guard<std::mutex> lock(UMI_NS_MAP_MUTEX);
        auto it = UMI_NS_MAP.find(key);
        if (it != UMI_NS_MAP.end()) {
          ns = it->second;
        }
      }
      if (ns == none) {
        ns = minEditDis(umi[umi_id1[i]], umi[umi_id2[j]], k);
        std::lock_guard<std::mutex> lock(UMI_NS_MAP_MUTEX);
        UMI_NS_MAP[key] = ns;
      }
      if (ns <= thresh) {
        std::vector<int> sub_ns = { umi_id1[i], umi_id2[j], ns };
        umi_ns.push_back(sub_ns);
      }
    }
  }
  return (umi_ns);
}


void initialize(std::vector<std::string> umi){
  // 清理并按需初始化稀疏缓存与映射
  UMI_NS_MAP.clear();
  UMI_CORRES.clear();

  int umi_size = umi.size();
  if (umi_size == 0) return;

  // 使用std::set保持与原始实现一致的字典序
  std::set<std::string> umi_set(umi.begin(), umi.end());
  std::vector<std::string> umi_uniq;
  umi_uniq.assign(umi_set.begin(), umi_set.end());

  // 按字典序构建哈希索引 -> O(1) 映射到唯一索引
  std::unordered_map<std::string, int> uniq_idx;
  uniq_idx.reserve(umi_uniq.size());
  for (int i = 0; i < (int)umi_uniq.size(); ++i) {
    uniq_idx.emplace(umi_uniq[i], i);
  }

  // 构建UMI_CORRES按需大小映射到唯一索引
  UMI_CORRES.resize(umi_size);
  for (int i = 0; i < umi_size; ++i) {
    UMI_CORRES[i] = uniq_idx[umi[i]];
  }

  // 对角线按需填充（自比对得分为UMI长度），无需遍历所有对
  int umi_len = umi[0].size();
  for (int u = 0; u < (int)umi_uniq.size(); ++u) {
    int id = pair2id(u, u);
    UMI_NS_MAP[id] = umi_len;
  }
}


// [[Rcpp::export]]
std::vector<std::vector<int> > umi_graph_table(std::vector<std::string> umi,
                              std::vector<std::string> isoform,
                              std::vector<int> count,
                              int sim_thresh,int iso_thresh,
                              std::string split,std::string sep,
                              int cores){
  int umi_len = umi.size();
  int isolen = isoform.size();
  int count_len = count.size();

  if(isolen != umi_len || isolen != count_len || umi_len != count_len){
    cout << "The size of isoforms and umi don't match!" << endl;
  }

  // 设置并行线程数（>=1）
  if (cores < 1) cores = 1;

  // 清理isoform解析缓存，避免跨调用无限增长
  ISO_SITES_CACHE.clear();

  std::set<std::string> iso_set(isoform.begin(), isoform.end());
  std::vector<std::string> iso_uniq;
  iso_uniq.assign(iso_set.begin(), iso_set.end());

  // 并行计算 iso_mid_dist，保持输出顺序与原来一致
  NumericMatrix iso_src = iso_mid_dist_parallel(iso_uniq,iso_thresh,
                                   split,sep);

  // 构建索引并转为线程友好的 std::vector<std::vector<int>>
  List iso_index = index(isoform,iso_uniq);
  std::vector<std::vector<int>> iso_index_vec;
  iso_index_vec.resize(iso_uniq.size());
  for (int i = 0; i < (int)iso_uniq.size(); ++i) {
    iso_index_vec[i] = as<std::vector<int>>(iso_index[i]);
  }

  initialize(umi);

  int iso_pair_count = iso_src.nrow();
  // 每个 iso 对的局部结果，按行号存放，最终顺序合并
  std::vector<std::vector<std::vector<int>>> parts(iso_pair_count);

  struct UmiWorker : RcppParallel::Worker {
    const std::vector<std::string>& umi;
    const std::vector<int>& count;
    const std::vector<std::vector<int>>& iso_index_vec;
    const NumericMatrix& iso_src;
    int sim_thresh;
    std::vector<std::vector<std::vector<int>>>& parts;

    UmiWorker(const std::vector<std::string>& umi_,
              const std::vector<int>& count_,
              const std::vector<std::vector<int>>& iso_index_vec_,
              const NumericMatrix& iso_src_,
              int sim_thresh_,
              std::vector<std::vector<std::vector<int>>>& parts_)
      : umi(umi_), count(count_), iso_index_vec(iso_index_vec_), iso_src(iso_src_),
        sim_thresh(sim_thresh_), parts(parts_) {}

    void operator()(std::size_t begin, std::size_t end) {
      for (std::size_t row = begin; row < end; ++row) {
        int i_idx = (int)iso_src(row,0);
        int j_idx = (int)iso_src(row,1);
        std::vector<std::vector<int>> temp_ns = umi_needle(umi, count,
                                       iso_index_vec[i_idx],
                                       iso_index_vec[j_idx],
                                       sim_thresh);
        parts[(int)row] = std::move(temp_ns);
      }
    }
  };

  UmiWorker worker(umi, count, iso_index_vec, iso_src, sim_thresh, parts);
  RcppParallel::parallelFor((std::size_t)0, (std::size_t)iso_pair_count, worker);

  // 合并结果（按 iso_src 行号升序，保持与单线程完全一致）
  std::vector<std::vector<int> > umi_ns;
  for(int i = 0;i < iso_pair_count;i++){
    if(!parts[i].empty()){
      umi_ns.insert(umi_ns.end(), parts[i].begin(), parts[i].end());
    }
  }

  return(umi_ns);
}

/*
// [[Rcpp::export]]
std::vector<std::vector<int> > umi_edit_table(std::vector<std::string> umi,
                                     std::vector<std::string> isoform,
                                     int edit_thresh,
                                     int k,
                                     int iso_thresh,
                                     std::string split,std::string sep){
  int umi_len = umi.size();
  int isolen = isoform.size();

  if(isolen != umi_len){
    cout << "The size of isoforms and umi don't match!" << endl;
  }

  set<std::string> iso_set(isoform.begin(), isoform.end());
  std::vector<std::string> iso_uniq;
  iso_uniq.assign(iso_set.begin(), iso_set.end());

  NumericMatrix iso_src = iso_mid_dist(iso_uniq,iso_thresh,
                                   split = split,sep = sep);
  //return(iso_src);
  List iso_index = index(isoform,iso_uniq);
  initialize(umi);

  int iso_pair_count = iso_src.nrow();
  std::vector<std::vector<int> > umi_ns;
  for(int i = 0;i < iso_pair_count;i++){
    std::vector<std::vector<int> > temp_ns = umi_edit(umi,
                                            iso_index[iso_src(i,0)],
                                            iso_index[iso_src(i,1)],
                                            edit_thresh,k);

    if(temp_ns.size() > 0){
      umi_ns.insert(umi_ns.end(),temp_ns.begin(),temp_ns.end());
    }
  }
  return(umi_ns);
}
*/
