#include "umi_cluster.h"
#include <unordered_map>

// 保留原函数签名（未在优化后使用），以兼容现有头文件与潜在引用
int selectSum(std::map<std::string,int> count, std::vector<std::string> id){
  int len = id.size(), sum = 0;
  for(int i = 0; i < len; i++){
    sum += count[id[i]];
  }
  return sum;
}

// 双指针在已排序邻居列表上直接累加共享邻居读取数（避免构造中间交集容器）
// a 与 b 必须已按相同比较准则排序（此处为整数 ID 的升序）
static inline int sumIntersectionCounts(const std::vector<int>& a,
                                        const std::vector<int>& b,
                                        const std::vector<int>& count_by_id) {
  int s = 0;
  std::size_t i = 0, j = 0;
  while (i < a.size() && j < b.size()) {
    int va = a[i];
    int vb = b[j];
    if (va < vb) {
      ++i;
    } else if (vb < va) {
      ++j;
    } else {
      // 相等：为共享邻居，直接累加其读取数
      s += count_by_id[va];
      ++i;
      ++j;
    }
  }
  return s;
}

// [[Rcpp::export]]
DataFrame shareNeighbor(std::vector<std::string> index, List neighbor, NumericVector count){
  const int len = static_cast<int>(index.size());

  // 1) 构建名称 -> ID 的映射，以及按 ID 的读取数数组
  std::unordered_map<std::string, int> name2id;
  name2id.reserve(static_cast<std::size_t>(len) * 2);
  for (int i = 0; i < len; ++i) {
    name2id.emplace(index[i], i);
  }

  std::vector<int> count_by_id(len);
  for (int i = 0; i < len; ++i) {
    count_by_id[i] = static_cast<int>(count[i]);
  }

  // 2) 将邻居从字符串转换为整数 ID，并在 C++ 侧排序（整数比较更快）
  std::vector<std::vector<int> > neighbors_by_id;
  neighbors_by_id.resize(len);

  std::size_t total_edges = 0;
  for (int i = 0; i < len; ++i) {
    // 原实现：std::vector<std::string> node = neighbor[i];
    // 这里保持一致的取法，然后转换为 ID
    std::vector<std::string> node = neighbor[i];
    auto& nb = neighbors_by_id[i];
    nb.reserve(node.size());
    for (const auto& s : node) {
      auto it = name2id.find(s);
      if (it != name2id.end()) {
        nb.push_back(it->second);
      }
      // 若出现不在 index 内的邻居，原代码访问会在后续取 neighbor_sort[j] 时出错；
      // 这里选择忽略该邻居，等价于与不存在的节点求交（贡献为 0），
      // 与预期逻辑一致且更健壮。
    }
    std::sort(nb.begin(), nb.end()); // 不去重，保持与原 set_intersection 对重复计数一致
    total_edges += nb.size();
  }

  // 3) 预留输出容量，降低扩容开销
  std::vector<std::string> id1;
  std::vector<std::string> id2;
  std::vector<int> share;
  id1.reserve(total_edges);
  id2.reserve(total_edges);
  share.reserve(total_edges);

  // 4) 主循环：对每个 (i, j) 计算共享邻居读取数（双指针，无中间 intersection 向量）
  for (int i = 0; i < len; ++i) {
    const auto& node1 = neighbors_by_id[i];
    for (int j_id : node1) {
      if (j_id < 0 || j_id >= len) {
        // 理论上不会发生；若发生则跳过
        continue;
      }
      const auto& node2 = neighbors_by_id[j_id];

      int n = sumIntersectionCounts(node1, node2, count_by_id);

      id1.push_back(index[i]);
      id2.push_back(index[j_id]);
      share.push_back(n);
    }
  }

  DataFrame df = DataFrame::create(Named("node1") = id1, Named("node2") = id2, Named("share") = share);
  return df;
}
