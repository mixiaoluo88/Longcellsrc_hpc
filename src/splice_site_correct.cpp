#include "splice_site_correct.h"
#include <unordered_set>
#include <sstream>
#include <RcppParallel.h>
// [[Rcpp::depends(RcppParallel)]]
#include <mutex>

std::vector<std::string> splice_site_cpp(const std::string& input, const std::string& delimiters) {
  std::vector<std::string> tokens;
  istringstream stream(input);
  std::string token;

  while (getline(stream, token)) {
    size_t startPos = 0;
    size_t endPos;

    while ((endPos = token.find_first_of(delimiters, startPos)) != std::string::npos) {
      if (endPos != startPos) {
        tokens.push_back(token.substr(startPos, endPos - startPos));
      }

      startPos = endPos + 1;
    }

    if (startPos < token.length()) {
      tokens.push_back(token.substr(startPos));
    }
  }

  return tokens;
}

std::string getSubString(
    const std::string& strValue,
    const std::string& startChar,
    const std::string& endChar)
{
  std::string subString = "";
  // Get index position of first character
  size_t startPos = strValue.find(startChar);
  // Get index position of second character
  size_t endPos = strValue.rfind(endChar);
  // Check if both the characters exists in string
  if( startPos != std::string::npos &&
      endPos != std::string::npos && startPos != endPos)
  {
    // Get substring from start to end character
    subString = strValue.substr(startPos + 1, endPos - startPos - 1);
  }
  return subString;
}

std::map<std::string, int> isoform_count(std::vector<std::string> isoform,const std::string sep){
  std::map<std::string, int> isoCounts;

  int len = isoform.size();
  std::string temp = "";
  for(int i = 0;i < len;i++){
    temp = getSubString(isoform[i],sep,sep);
    isoCounts[temp]++;
  }
  return(isoCounts);
}


std::unordered_map<std::string, int> splice_site_count_cpp(std::vector<std::string> isoform,
                                            const std::string split,const std::string sep){

  std::map<std::string, int> isoCounts = isoform_count(isoform,sep);
  std::unordered_map<std::string, int> siteCounts;
  std::unordered_map<std::string, std::vector<std::string>> split_cache;

  for (const auto& pair : isoCounts) {
    const std::string& key = pair.first;
    auto it = split_cache.find(key);
    if (it == split_cache.end()) {
      auto sites_vec = splice_site_cpp(key, split + sep);
      it = split_cache.emplace(key, std::move(sites_vec)).first;
    }
    const std::vector<std::string>& sites = it->second;

    int len = static_cast<int>(sites.size());
    for (int i = 0; i < len; ++i) {
      siteCounts[sites[i]] += pair.second;
    }
  }

  return(siteCounts);
}

// 并行版：对 isoCounts 的 (key,count) 列表分块归约，减少锁开销
struct SiteCountWorker : RcppParallel::Worker {
  const std::vector<std::pair<std::string,int>>& items;
  const std::unordered_map<std::string, std::vector<std::string>>& split_cache;
  std::unordered_map<std::string,int>& siteCounts;
  std::mutex& mtx;

  SiteCountWorker(const std::vector<std::pair<std::string,int>>& items_,
                  const std::unordered_map<std::string, std::vector<std::string>>& split_cache_,
                  std::unordered_map<std::string,int>& siteCounts_,
                  std::mutex& mtx_)
    : items(items_), split_cache(split_cache_), siteCounts(siteCounts_), mtx(mtx_) {}

  void operator()(std::size_t begin, std::size_t end) {
    std::unordered_map<std::string,int> local;
    for (std::size_t idx = begin; idx < end; ++idx) {
      const auto& kv = items[idx];
      const std::string& key = kv.first;
      int cnt = kv.second;
      auto it = split_cache.find(key);
      if (it == split_cache.end()) continue; // 理论上不会发生
      const std::vector<std::string>& sites = it->second;
      for (const auto& s : sites) {
        local[s] += cnt;
      }
    }
    std::lock_guard<std::mutex> lock(mtx);
    for (const auto& p : local) {
      siteCounts[p.first] += p.second;
    }
  }
};

// [[Rcpp::export]]
std::unordered_map<std::string, int> splice_site_count_cpp_parallel(std::vector<std::string> isoform,
                                            const std::string split,const std::string sep, int cores){
  // 线程数由 R 层控制；这里保持与 bc.cpp 的风格，只做参数校验
  if (cores < 1) cores = 1;

  // 仍然使用与串行版本一致的 isoCounts 构造，保持逻辑完全一致
  std::map<std::string, int> isoCounts = isoform_count(isoform,sep);

  // 构建 split_cache（只读）
  std::unordered_map<std::string, std::vector<std::string>> split_cache;
  split_cache.reserve(isoCounts.size() * 2);
  for (const auto& pair : isoCounts) {
    const std::string& key = pair.first;
    auto it = split_cache.find(key);
    if (it == split_cache.end()) {
      auto sites_vec = splice_site_cpp(key, split + sep);
      split_cache.emplace(key, std::move(sites_vec));
    }
  }

  // 构建 ordered_sites：按串行路径的首次出现顺序去重，复刻列名顺序
  std::vector<std::string> ordered_sites;
  ordered_sites.reserve(isoCounts.size() * 8);
  std::unordered_set<std::string> seen_sites;
  seen_sites.reserve(isoCounts.size() * 8);
  for (const auto& kv : isoCounts) {
    auto it_sc = split_cache.find(kv.first);
    if (it_sc == split_cache.end()) continue;
    const std::vector<std::string>& sites_vec = it_sc->second;
    for (const auto& s : sites_vec) {
      if (seen_sites.insert(s).second) {
        ordered_sites.push_back(s);
      }
    }
  }

  // 准备 items 列表
  std::vector<std::pair<std::string,int>> items;
  items.reserve(isoCounts.size());
  for (const auto& kv : isoCounts) {
    items.emplace_back(kv.first, kv.second);
  }

  // 并行累计（局部 -> 全局），随后重建最终 map 以复刻串行迭代顺序
  std::unordered_map<std::string,int> siteCounts; // 聚合计数
  std::mutex mtx;

  SiteCountWorker worker(items, split_cache, siteCounts, mtx);
  RcppParallel::parallelFor((std::size_t)0, (std::size_t)items.size(), worker);

  // 构造最终 map：按 ordered_sites 顺序 emplace，确保迭代顺序与串行一致
  std::unordered_map<std::string,int> finalCounts;
  for (const auto& s : ordered_sites) {
    auto itc = siteCounts.find(s);
    if (itc != siteCounts.end()) {
      finalCounts.emplace(s, itc->second);
    }
  }
  return finalCounts;
}


bool isin(const std::string element,const StringVector vec){
  int len = vec.size();
  for (int i = 0; i < len; i++) {
    if (vec[i] == element)
      return true;
  }
  return false;
}

// 高效 O(1) 版本：在热点路径中先将 StringVector 转换为 unordered_set
std::unordered_set<std::string> make_hashset(const StringVector& vec){
  std::unordered_set<std::string> s;
  s.reserve(static_cast<size_t>(vec.size()) * 2);
  for (int i = 0; i < vec.size(); ++i) {
    s.insert(Rcpp::as<std::string>(vec[i]));
  }
  return s;
}

inline bool isin(const std::string& element, const std::unordered_set<std::string>& set){
  return set.find(element) != set.end();
}

// 并行版：Isoform 主循环（len > 0）与备选分支（len == 0）
// 线程策略：每个 i 写入独占行缓冲，合并阶段按照 i 升序压缩，保持与串行一致的顺序
struct IsoRowWorker : RcppParallel::Worker {
  const std::vector<std::string>& isoform;
  const std::unordered_map<std::string, std::vector<std::string>>& iso_split_cache;
  const std::unordered_set<std::string>& ss_set;
  const std::unordered_map<std::string,int>& name_to_index;
  int len;

  std::vector<int>& inc_mask;
  std::vector<std::string>& start_buf;
  std::vector<std::string>& end_buf;
  std::vector<double>& mid_buf; // 行主序：i * len + j

  IsoRowWorker(const std::vector<std::string>& isoform_,
               const std::unordered_map<std::string, std::vector<std::string>>& iso_split_cache_,
               const std::unordered_set<std::string>& ss_set_,
               const std::unordered_map<std::string,int>& name_to_index_,
               int len_,
               std::vector<int>& inc_mask_,
               std::vector<std::string>& start_buf_,
               std::vector<std::string>& end_buf_,
               std::vector<double>& mid_buf_)
    : isoform(isoform_), iso_split_cache(iso_split_cache_),
      ss_set(ss_set_), name_to_index(name_to_index_), len(len_),
      inc_mask(inc_mask_), start_buf(start_buf_), end_buf(end_buf_), mid_buf(mid_buf_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      const std::string& iso = isoform[i];
      auto it_cache = iso_split_cache.find(iso);
      if (it_cache == iso_split_cache.end()) continue; // 理论上不会发生
      const std::vector<std::string>& site = it_cache->second;
      int iso_len = static_cast<int>(site.size());
      std::string start = site[0];
      std::string finish = site[iso_len-1];

      bool flag = false;
      for (int k = 1; k < iso_len - 1; ++k) {
        const std::string& s = site[k];
        auto itn = name_to_index.find(s);
        if (itn != name_to_index.end()) {
          mid_buf[i * len + itn->second] = 1.0;
        } else {
          flag = true;
          break;
        }
      }

      if(!flag){
        inc_mask[i] = 1;
        start_buf[i] = start;
        end_buf[i] = finish;
      }
    }
  }
};

struct IsoLen2Worker : RcppParallel::Worker {
  const std::vector<std::string>& isoform;
  const std::unordered_map<std::string, std::vector<std::string>>& iso_split_cache;

  std::vector<int>& sel_mask;
  std::vector<std::string>& start_buf;
  std::vector<std::string>& end_buf;

  IsoLen2Worker(const std::vector<std::string>& isoform_,
                const std::unordered_map<std::string, std::vector<std::string>>& iso_split_cache_,
                std::vector<int>& sel_mask_,
                std::vector<std::string>& start_buf_,
                std::vector<std::string>& end_buf_)
    : isoform(isoform_), iso_split_cache(iso_split_cache_),
      sel_mask(sel_mask_), start_buf(start_buf_), end_buf(end_buf_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      const std::string& iso = isoform[i];
      auto it_cache = iso_split_cache.find(iso);
      if (it_cache == iso_split_cache.end()) continue;
      const std::vector<std::string>& site = it_cache->second;
      int iso_len = static_cast<int>(site.size());
      if(iso_len == 2){
        sel_mask[i] = 1;
        start_buf[i] = site[0];
        end_buf[i] = site[iso_len-1];
      }
    }
  }
};

// [[Rcpp::export]]
List splice_site_table_cpp(std::vector<std::string> isoform,
                                    const std::string split,const std::string sep,
                                    const int splice_site_thresh){

  std::unordered_map<std::string, int> ss_count = splice_site_count_cpp(isoform,split,sep);

  StringVector ss;
  for(auto pair : ss_count){
    if(pair.second >= splice_site_thresh){
      ss.push_back(pair.first);
    }
  }

  int len = ss.size();

  std::vector<int> id_vec;
  std::vector<std::string> start_vec;
  std::vector<std::string> end_vec;

  int iso_size = isoform.size();
  if(len > 0){
    NumericVector temp_ss (len);
    temp_ss.names()=ss;

    NumericMatrix mid_splice_sites(iso_size,len);

    // 预构建高频剪接位点的哈希集合与名称->列索引映射，加速 membership 与赋值
    std::unordered_set<std::string> ss_set;
    ss_set.reserve(len * 2);
    std::unordered_map<std::string, int> name_to_index;
    name_to_index.reserve(len * 2);
    for (int j = 0; j < len; ++j) {
      std::string key = Rcpp::as<std::string>(ss[j]);
      ss_set.insert(key);
      name_to_index.emplace(key, j);
    }

    // 缓存 iso 的分割结果，避免重复解析
    std::unordered_map<std::string, std::vector<std::string>> iso_split_cache;

    for(int i = 0;i < iso_size;i++){
      std::string iso = isoform[i];
      auto it_cache = iso_split_cache.find(iso);
      if (it_cache == iso_split_cache.end()) {
        auto vec = splice_site_cpp(iso, split + sep);
        it_cache = iso_split_cache.emplace(iso, std::move(vec)).first;
      }
      const std::vector<std::string>& site = it_cache->second;
      int iso_len = static_cast<int>(site.size());
      std::string start = site[0];
      std::string end = site[iso_len-1];

      temp_ss.fill(0);
      bool flag = false;
      for (int i = 1; i < iso_len - 1; ++i) {
        const std::string& s = site[i];
        if (ss_set.find(s) != ss_set.end()) {
          temp_ss[name_to_index[s]] = 1;
        } else {
          flag = true;
          break;
        }
      }

      if(!flag){
        id_vec.push_back(i+1);
        start_vec.push_back(start);
        end_vec.push_back(end);
        mid_splice_sites(start_vec.size()-1,_) = temp_ss;
      }
    }
    NumericMatrix out_splice_sites;
    if(start_vec.size() > 0){
      out_splice_sites = mid_splice_sites(Range(0,start_vec.size()-1),_);
      colnames(out_splice_sites) = ss;
    }
    List out = List::create(Named("id") = id_vec,
                          Named("start") = start_vec,
                          Named("mid") = out_splice_sites,
                          Named("end") = end_vec);
    return(out);
    }
  else{
    // 缓存 iso 的分割结果，避免重复解析
    std::unordered_map<std::string, std::vector<std::string>> iso_split_cache;
    for(int i = 0;i < iso_size;i++){
      std::string iso = isoform[i];
        auto it_cache = iso_split_cache.find(iso);
        if (it_cache == iso_split_cache.end()) {
          auto vec = splice_site_cpp(iso, split + sep);
          it_cache = iso_split_cache.emplace(iso, std::move(vec)).first;
        }
        const std::vector<std::string>& site = it_cache->second;
        int iso_len = static_cast<int>(site.size());
      if(iso_len == 2){
        std::string start = site[0];
        std::string end = site[iso_len-1];
        id_vec.push_back(i+1);
        start_vec.push_back(start);
        end_vec.push_back(end);
      }
    }
    List out = List::create(Named("id") = id_vec,
                          Named("start") = start_vec,
                          Named("end") = end_vec);
    return(out);
  }
}

// [[Rcpp::export]]
List splice_site_table_cpp_parallel(std::vector<std::string> isoform,
                                    const std::string split,const std::string sep,
                                    const int splice_site_thresh, int cores){

  if (cores < 1) cores = 1;

  // 并行计数（保持逻辑一致）
  std::unordered_map<std::string, int> ss_count = splice_site_count_cpp_parallel(isoform,split,sep,cores);

  StringVector ss;
  for(auto pair : ss_count){
    if(pair.second >= splice_site_thresh){
      ss.push_back(pair.first);
    }
  }

  int len = ss.size();

  std::vector<int> id_vec;
  std::vector<std::string> start_vec;
  std::vector<std::string> end_vec;

  int iso_size = isoform.size();

  if(len > 0){
    // 构建索引与集合
    std::unordered_set<std::string> ss_set;
    ss_set.reserve(len * 2);
    std::unordered_map<std::string, int> name_to_index;
    name_to_index.reserve(len * 2);
    for (int j = 0; j < len; ++j) {
      std::string key = Rcpp::as<std::string>(ss[j]);
      ss_set.insert(key);
      name_to_index.emplace(key, j);
    }

    // 构建 iso 分割缓存（只读）
    std::unordered_map<std::string, std::vector<std::string>> iso_split_cache;
    iso_split_cache.reserve(iso_size * 2);
    for (int i = 0; i < iso_size; ++i) {
      const std::string& iso = isoform[i];
      auto it_cache = iso_split_cache.find(iso);
      if (it_cache == iso_split_cache.end()) {
        auto vec = splice_site_cpp(iso, split + sep);
        iso_split_cache.emplace(iso, std::move(vec));
      }
    }

    // 预分配缓冲
    std::vector<int> inc_mask(iso_size, 0);
    std::vector<std::string> start_buf(iso_size);
    std::vector<std::string> end_buf(iso_size);
    std::vector<double> mid_buf(static_cast<size_t>(iso_size) * static_cast<size_t>(len), 0.0);

    IsoRowWorker worker(isoform, iso_split_cache, ss_set, name_to_index, len,
                        inc_mask, start_buf, end_buf, mid_buf);
    RcppParallel::parallelFor((std::size_t)0, (std::size_t)iso_size, worker);

    // 合并阶段（保序）
    int keep = 0;
    for (int i = 0; i < iso_size; ++i) if (inc_mask[i]) ++keep;

    NumericMatrix out_splice_sites;
    if (keep > 0) {
      out_splice_sites = NumericMatrix(keep, len);
      int row = 0;
      for (int i = 0; i < iso_size; ++i) {
        if (!inc_mask[i]) continue;
        id_vec.push_back(i+1);
        start_vec.push_back(start_buf[i]);
        end_vec.push_back(end_buf[i]);
        for (int j = 0; j < len; ++j) {
          out_splice_sites(row, j) = mid_buf[static_cast<size_t>(i) * static_cast<size_t>(len) + static_cast<size_t>(j)];
        }
        ++row;
      }
      colnames(out_splice_sites) = ss;
    }

    List out = List::create(Named("id") = id_vec,
                            Named("start") = start_vec,
                            Named("mid") = out_splice_sites,
                            Named("end") = end_vec);
    return out;
  } else {
    // len == 0 的备选分支并行化
    std::unordered_map<std::string, std::vector<std::string>> iso_split_cache;
    iso_split_cache.reserve(iso_size * 2);
    for (int i = 0; i < iso_size; ++i) {
      const std::string& iso = isoform[i];
      auto it_cache = iso_split_cache.find(iso);
      if (it_cache == iso_split_cache.end()) {
        auto vec = splice_site_cpp(iso, split + sep);
        iso_split_cache.emplace(iso, std::move(vec));
      }
    }

    std::vector<int> sel_mask(iso_size, 0);
    std::vector<std::string> start_buf(iso_size);
    std::vector<std::string> end_buf(iso_size);

    IsoLen2Worker w2(isoform, iso_split_cache, sel_mask, start_buf, end_buf);
    RcppParallel::parallelFor((std::size_t)0, (std::size_t)iso_size, w2);

    // 合并（保序）
    for (int i = 0; i < iso_size; ++i) {
      if (!sel_mask[i]) continue;
      id_vec.push_back(i+1);
      start_vec.push_back(start_buf[i]);
      end_vec.push_back(end_buf[i]);
    }

    List out = List::create(Named("id") = id_vec,
                            Named("start") = start_vec,
                            Named("end") = end_vec);
    return out;
  }
}

// [[Rcpp::export]]
LogicalMatrix matrix_xor(IntegerMatrix mat) {
  int n = mat.nrow(), m = mat.ncol();
  LogicalMatrix result(n, n);

  for (int i = 0; i < n; ++i) {
    result(i, i) = true; // self is always non-conflicting
    for (int j = i + 1; j < n; ++j) {
      bool conflict = false;
      for (int k = 0; k < m; ++k) {
        int vi = mat(i, k);
        int vj = mat(j, k);
        if (vi != NA_INTEGER && vj != NA_INTEGER && vi != vj) {
          conflict = true;
          break;
        }
      }
      result(i, j) = result(j, i) = !conflict;
    }
  }

  return result;
}
