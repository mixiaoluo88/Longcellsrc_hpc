#include "umi_dist.h"
#include "reads_filter.h"



int iso2_dis(std::string a,std::string b,
             const std::string split,
             const std::string sep){
  if(a == b){
    return(0);
  }
  std::vector<int> sites_a = isoform2sites(a, split,sep);
  std::vector<int> sites_b = isoform2sites(b, split,sep);

  int a_size = sites_a.size();
  int b_size = sites_b.size();

  int i =0,j = 0, intersect = 0;
  while(i < a_size/2){
    if(sites_a[2*i] > sites_b[2*j+1]){
      if(j == b_size/2-1){
        break;
      }
      j++;
    }
    else if(sites_a[2*i+1] < sites_b[2*j]){
      i++;
    }
    else{
      intersect += bin2_intersect(sites_a[2*i],sites_a[2*i+1],
                                  sites_b[2*j],sites_b[2*j+1]);
      i++;
    }
  }

  int diff = iso_len(sites_a) + iso_len(sites_b) - 2*intersect;
  return(diff);
}
/*
  优化点（不改变核心逻辑与结果一致性）：
  - 批量预解析 isoforms，缓存 sites 与 iso_len，避免重复解析与长度计算。
  - 外层剪枝：|lenA - lenB| > thresh 直接跳过；整体不相交时直接计算 diff。
  - 双指针早停：在无法使最终 diff ≤ thresh 的情况下提前终止，保持筛选结果不变。
*/
// [[Rcpp::export]]
DataFrame isos_dis(const std::vector<std::string> isoforms,const int thresh,
             const std::string split,const std::string sep){
  int n = isoforms.size();

  // 批量预解析与缓存长度/边界
  std::vector<std::vector<int>> sites(n);
  std::vector<int> lens(n);
  std::vector<int> minStart(n);
  std::vector<int> maxEnd(n);
  for (int i = 0; i < n; ++i) {
    sites[i] = isoform2sites(isoforms[i], split, sep);
    lens[i] = iso_len(sites[i]);
    if (!sites[i].empty()) {
      minStart[i] = sites[i][0];
      maxEnd[i]   = sites[i][(int)sites[i].size() - 1];
    } else {
      minStart[i] = 0;
      maxEnd[i]   = 0;
    }
  }

  std::vector<int> node1;
  std::vector<int> node2;
  std::vector<int> dis;

  // 双指针早停版本（内部lambda），不改变推进逻辑，仅加入安全早停
  auto iso2_dis_pruned = [&](const std::vector<int>& A, int lenA,
                             const std::vector<int>& B, int lenB,
                             int thr) -> int {
    int a_size = (int)A.size();
    int b_size = (int)B.size();
    int i = 0, j = 0, intersect = 0;
    int consumedA = 0, consumedB = 0;
    auto segLenA = [&](int idx) { return A[2*idx + 1] - A[2*idx] + 1; };
    auto segLenB = [&](int idx) { return B[2*idx + 1] - B[2*idx] + 1; };

    while (i < a_size/2) {
      if (A[2*i] > B[2*j + 1]) {
        if (j == b_size/2 - 1) {
          break;
        }
        consumedB += segLenB(j);
        ++j;
      } else if (A[2*i + 1] < B[2*j]) {
        consumedA += segLenA(i);
        ++i;
      } else {
        intersect += bin2_intersect(A[2*i], A[2*i + 1], B[2*j], B[2*j + 1]);
        consumedA += segLenA(i);
        ++i;
      }
      int remainingA = lenA - consumedA;
      int remainingB = lenB - consumedB;
      int bestIntersect = intersect + (remainingA < remainingB ? remainingA : remainingB);
      int lowerBoundDiff = lenA + lenB - 2 * bestIntersect;
      if (lowerBoundDiff > thr) {
        return thr + 1; // 保持筛选逻辑不变：返回一个大于阈值的值
      }
    }
    return lenA + lenB - 2 * intersect;
  };

  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
      // 自身对与阈值一致性
      if (i == j) {
        if (0 <= thresh) {
          node1.push_back(i + 1);
          node2.push_back(j + 1);
          dis.push_back(0);
        }
        continue;
      }

      // 长度下界剪枝：最小可能距离为 |lenA - lenB|
      int lenDiff = lens[i] - lens[j];
      if (lenDiff < 0) lenDiff = -lenDiff;
      if (lenDiff > thresh) {
        continue;
      }

      // 空向量或整体不相交剪枝：交叠为0，直接计算 diff
      if (sites[i].empty() || sites[j].empty() ||
          maxEnd[i] < minStart[j] || maxEnd[j] < minStart[i]) {
        int diff = lens[i] + lens[j];
        if (diff <= thresh) {
          node1.push_back(i + 1);
          node2.push_back(j + 1);
          dis.push_back(diff);
        }
        continue;
      }

      // 双指针早停比较
      int temp = iso2_dis_pruned(sites[i], lens[i], sites[j], lens[j], thresh);
      if (temp <= thresh) {
        node1.push_back(i + 1);
        node2.push_back(j + 1);
        dis.push_back(temp);
      }
    }
  }

  DataFrame out = DataFrame::create(Named("node1") = node1 , Named("node2") = node2, Named("dis") = dis);
  return(out);
}

// [[Rcpp::export]]
NumericVector size_filter_cpp(NumericVector size,double ratio){
  int n = size.size();
  double left = 0, right = sum(size);
  int id = 0;
  double diff = 100;
  for(int i = 0;i < n;i++){
    left += size[i];
    right -= size[i];
    double thresh = left-right*ratio/(1-ratio);
    //Rcout << left<< "-" << right*ratio/(1-ratio) << endl;
    if(diff > abs(thresh)){
      diff = abs(thresh);
      id = i;
    }
    if(thresh >= 0){
      break;
    }
  }
  NumericVector weight(n,0.0);
  weight[size > size[id]] = 1;
  weight[size == size[id]] = (sum(size <= size[id])-double(id)-1.0)/sum(size == size[id]);
  return(weight);
}

// Parse a single isoform string into numeric vector of sites
static inline void parse_sites(const char* p, std::vector<double>& v) {
  v.clear();
  double cur = 0.0;
  bool in_num = false;
  bool seen_dot = false;
  double frac = 0.1;

  for (; *p; ++p) {
    char c = *p;
    if (c == 32) continue; // skip spaces

    if ((c >= 48 && c <= 57)) { // digit
      if (!in_num) { in_num = true; cur = 0.0; seen_dot = false; frac = 0.1; }
      if (!seen_dot) {
        cur = cur * 10.0 + (c - 48);
      } else {
        cur += (c - 48) * frac;
        frac *= 0.1;
      }
    } else if (c == 46) { // dot
      if (!in_num) { in_num = true; cur = 0.0; }
      if (!seen_dot) { seen_dot = true; frac = 0.1; }
    } else {
      if (in_num) { v.push_back(cur); in_num = false; }
      // any non-numeric char (e.g., sep or split) is a delimiter
    }
  }
  if (in_num) v.push_back(cur);
}

// [[Rcpp::export]]
Rcpp::NumericVector isos_len_cpp(Rcpp::CharacterVector isos) {
  const int n = isos.size();
  Rcpp::NumericVector out(n);
  std::vector<double> buf; buf.reserve(16);

  for (int i = 0; i < n; ++i) {
    if (isos[i] == NA_STRING) { out[i] = NA_REAL; continue; }
    const char* p = Rf_translateCharUTF8(isos[i]);
    parse_sites(p, buf);
    const int m = (int)buf.size();
    double s = 0.0;
    for (int j = 0; j + 1 < m; j += 2) s += (buf[j + 1] - buf[j]); // by pairs
    out[i] = s + m / 2.0;  // + n/2 like your iso_len()
  }
  return out;
}
