#include "tag_extraction.h"
#include <unordered_set>
#include <unordered_map>
#include <numeric>
#include <algorithm>
#include <array>
#include <queue>

/*
// [[Rcpp::export]]
std::vector<std::string> extractSoftclip(std::string seq,StringVector mark,NumericVector count,
                                         const std::string strand,int toolkit,
                                         const int search_len,const int polyA_bin,
                                         const int polyA_count,const int polyA_len){
  // extract softclips at both ends
  std::string softclip_5 = "";
  std::string softclip_3 = "";

  int len = mark.size();
  if(len > 0){
    if(mark[0] == "S"){
      int start = 0;
      int end = count[0];
      softclip_5 = seq.substr(start,end-start);
    }
    if(mark[len-1] == "S"){
      int start = seq.size() - count[len-1] + 1;
      softclip_3 = seq.substr(start);
    }
  }

  // extract softclips at both ends
  std::string search_seq = "";
  bool polyA_exist = false;
  if(softclip_5.size() > 0 || softclip_3.size() > 0){
    int site = 0;
    if(strand == "+"){
      polyA_exist = polyADetect(softclip_3,polyA_bin,polyA_count);
      if(toolkit == 5){
        site = std::max(0,int(softclip_5.size()-search_len + 1));
        search_seq = softclip_5.substr(site);
      }
      else if(toolkit == 3){
        softclip_3 = reverseComplement(polyARm(softclip_3,polyA_len));
        site = std::max(0,int(softclip_3.size()-search_len + 1));
        search_seq = softclip_3.substr(site);
      }
    }
    else{
      polyA_exist = polyADetect(reverseComplement(softclip_5),polyA_bin,polyA_count);
      if(toolkit == 5){
        softclip_3 = reverseComplement(softclip_3);
        site = std::max(0,int(softclip_3.size()-search_len + 1));
        search_seq = softclip_3.substr(site);
      }
      else if(toolkit == 3){
        softclip_5 = polyARm(reverseComplement(softclip_5),polyA_len);
        softclip_5 = reverseComplement(softclip_5);
        site = std::max(0,int(softclip_5.size()-search_len + 1));
        search_seq = softclip_5.substr(site);
      }
    }
  }
  std::vector<std::string> out = {search_seq,std::to_string(polyA_exist)};
  return(out);
}
 */

std::string filePrefix(const std::string& path) {
  // Find the last occurrence of '/' or '\'
  size_t last_slash = path.find_last_of("/\\");
  if (last_slash == std::string::npos) {
    last_slash = -1; // No directory separator found
  }
  // Find the last occurrence of '.'
  size_t last_dot = path.find_last_of('.');
  if (last_dot == std::string::npos) {
    last_dot = path.length(); // No extension found
  }
  // Extract file name prefix (name without extension)
  return path.substr(last_slash + 1, last_dot - last_slash - 1);
}

void writeSeq(vector<KSeq> records,string path){
  SeqStreamOut oss(path.c_str(),true, format::fastq);

  for(auto record:records){
    oss << record;
  }
}

// [[Rcpp::export]]
void fastqSplit(const char* fastq_path,const char* out_path,const int batch){

  KSeq record;
  SeqStreamIn iss(fastq_path);

  std::string input(fastq_path);
  std::string prefix = filePrefix(input);

  std::string output(out_path);
  std::string suffix = ".fq.gz";
  std::string sep = "/";
  std::string split = "_";

  int id = 0,i = 0;
  std::string out_name = "";
  vector<KSeq> container;

  while (iss >> record){
    container.push_back(record);
    i++;
    if(i >= batch){
      i = 0;
      out_name = (output+sep+prefix+split+to_string(id)+suffix);
      writeSeq(container,out_name);
      container.clear();
      id++;
    }
  }
}

//' extractTagFastq
 //'
 //' This function extract the tag region for a fastq.
 //'
 //' @inheritParams extractTagFastq
 //' @param fastq_path The filename of the input fastq.
 //' @param out_path The filename for the output polished fastq.
 //' @return A dataframe including the read name, the tag region and the polyA existence for each read.
 //' @export
// [[Rcpp::export]]
DataFrame extractTagFastq(const char* fastq_path,const char* out_path,
                                         const std::string adapter, const int toolkit,
                                         const int window, const int step,
                                         const int left_flank, const int right_flank, const bool drop,
                                         const int polyA_bin,
                                         const int polyA_base_count,const int polyA_len){

  KSeq record;
  SeqStreamIn iss(fastq_path);
  SeqStreamOut oss(out_path,true, format::fastq);

  std::vector<std::string> names;
  std::vector<std::string> tags;
  std::vector<std::string> polyAs;

  std::vector<std::string> tag;
  int i = 0, j = 0;
  while (iss >> record) {
    i++;
    if(i % 100 == 0){
      checkUserInterrupt();
    }
    tag = extractTag(record,adapter,toolkit,window,step,
                     left_flank, right_flank, drop,
                     polyA_bin, polyA_base_count, polyA_len);
    if(tag[4] == "1"){
      j++;
    }
    //cout << tag[0] << endl << tag[1] << endl << tag[2] << endl << tag[3] << endl;
    if(tag[0].size() >= 30){
      names.push_back(record.name);
      tags.push_back(tag[0]);

      record.seq = tag[1];
      record.qual = tag[2];

      polyAs.push_back(tag[3]);

      oss << record;
    }
  }
  Rcpp::Rcout << "In total " << j << " reads out of " << i << " reads are identified with a valid adapter." << endl;
  Rcpp::Rcout << "Within them, " << tags.size() << " reads are identified with a valid tag region." << endl;
  DataFrame out = DataFrame::create(Named("name") = names, Named("tag") = tags, Named("polyA") = polyAs);
  return(out);
}

//' extractTag
 //'
 //' This function extract the tag region for a read
 //'
 //' @inheritParams extractTag
 //' @param polyA_bin The window to search for polyA.
 //' @param polyA_base_count The minimum threshold for the times that the base appears in the sequence.
 //' @param polyA_len The maximum length of polyA to be preserved in the trimmed cDNA.
 //' @param flank The size of the flank sequence when extract the UMI
 //' @return A string vector including read name, trimmed sequence, trimmed read quality and
 //' polyA existence for a read.
std::vector<std::string> extractTag(KSeq record, const std::string adapter,
                                    const int toolkit,
                                    const int window, const int step,
                                    const int left_flank, const int right_flank, const bool drop,
                                    const int polyA_bin, const int polyA_base_count,const int polyA_len){
  std::string seq = record.seq;
  std::string qual = record.qual;

  int pos = -1, rpos = -1;

  // 延迟计算反向互补与其搜索，避免无谓的二次搜索
  std::string rseq;
  if(toolkit == 5){
    pos = strSlideSearch(seq,adapter,window,step,false);
    if(pos == -1){
      rseq = reverseComplement(seq);
      rpos = strSlideSearch(rseq,adapter,window,step,false);
    }
  }
  else if(toolkit == 3){
    pos = strSlideSearch(seq,adapter,window,step,true);
    if(pos == -1){
      rseq = reverseComplement(seq);
      rpos = strSlideSearch(rseq,adapter,window,step,true);
    }
  }

  std::string tag = "";
  bool flag = 1;
  bool polyA = 0;

  if(pos == -1 && rpos == -1){
    flag = 0;
  }
  else{
    if(pos == -1 && rpos != -1){
      // 仅在需要切换到反向时才计算反向的质量串
      seq = rseq;
      pos = rpos;
      std::string rqual(qual);
      std::reverse(rqual.begin(), rqual.end());
      qual = rqual;
    }

    const char base = 'A';
    polyA = polyADetect(seq,polyA_bin,polyA_base_count,base);

    if(pos != -1){
      if(drop){
        string left = seq.substr(std::max(0,pos-left_flank),std::min(pos,left_flank));
        string right = seq.substr(std::min(pos+adapter.size(),seq.size()),right_flank);
        tag = left+right;
      }
      else{
        tag = seq.substr(std::max(0,pos-left_flank),std::min(pos,left_flank)+adapter.size()+right_flank);
      }
      if(toolkit == 5){
        int start = std::min<int>(seq.size(),pos+adapter.size()+right_flank);
        seq = seq.substr(start);
        qual = qual.substr(start);
      }
      else if(toolkit == 3){
        int end = std::max(0,pos-left_flank);
        seq = seq.substr(0,end);
        qual = qual.substr(0,end);
      }
    }
  }

  std::vector<std::string> result;
  result.push_back(tag);
  result.push_back(seq);
  result.push_back(qual);
  result.push_back(std::to_string(polyA));
  result.push_back(std::to_string(flag));

  return(result);
}

/**
 * 轻量 Aho–Corasick 多模式搜索器
 * - 支持重复模式：终止节点保存多个 pattern 索引
 * - 使用 256 字符全表转移，避免 per-node unordered_map 的开销
 */
struct ACMatcher {
  std::vector<std::array<int, 256>> next;
  std::vector<int> fail;
  std::vector<std::vector<int>> out;   // terminal outputs: pattern indices
  std::vector<std::string> patterns;

  void clear() {
    next.clear();
    fail.clear();
    out.clear();
    patterns.clear();
  }

  int newNode() {
    next.emplace_back();
    next.back().fill(-1);
    fail.emplace_back(0);
    out.emplace_back();
    return static_cast<int>(next.size()) - 1;
  }

  void build(const std::vector<std::string>& pats) {
    clear();
    patterns = pats;
    newNode(); // root = 0

    // insert patterns
    for (int idx = 0; idx < static_cast<int>(patterns.size()); ++idx) {
      int state = 0;
      const std::string& s = patterns[idx];
      for (char c : s) {
        unsigned char uc = static_cast<unsigned char>(c);
        if (next[state][uc] == -1) {
          int nn = newNode();
          next[state][uc] = nn;
        }
        state = next[state][uc];
      }
      out[state].push_back(idx);
    }

    // build failure links + full transitions
    std::queue<int> q;
    for (int x = 0; x < 256; ++x) {
      int v = next[0][x];
      if (v == -1) {
        next[0][x] = 0;
      } else {
        fail[v] = 0;
        q.push(v);
      }
    }
    while (!q.empty()) {
      int u = q.front();
      q.pop();
      for (int x = 0; x < 256; ++x) {
        int v = next[u][x];
        if (v != -1) {
          fail[v] = next[fail[u]][x];
          // append outputs of fail state
          const auto& fo = out[fail[v]];
          if (!fo.empty()) out[v].insert(out[v].end(), fo.begin(), fo.end());
          q.push(v);
        } else {
          next[u][x] = next[fail[u]][x];
        }
      }
    }
  }

  // 回调返回 (pattern_idx, position)
  template <typename Callback>
  void search(const std::string& text, Callback cb) const {
    int state = 0;
    for (int j = 0; j < static_cast<int>(text.size()); ++j) {
      unsigned char uc = static_cast<unsigned char>(text[j]);
      state = next[state][uc];
      const auto& o = out[state];
      for (int idx : o) {
        int pos = j - static_cast<int>(patterns[idx].size()) + 1;
        if (pos >= 0) cb(idx, pos);
      }
    }
  }
};

//' strSlideSearch
 //'
 //' This function is to search for a substring in a string in a slide window way
 //'
 //' @inheritParams strSubset
 //' @param record A KSeq object recording a read in the fastq file.
 //' @param adapter A string to be searched in the read.
 //' @return An int to indicate the position of the adapter in the sequence, -1 if not found.
 //' @export
 // [[Rcpp::export]]
int strSlideSearch(std::string seq,const std::string adapter,
                   const int window, const int step,const bool first){
  // 先尝试精确匹配（保持原逻辑）
  size_t p = first ? seq.find(adapter) : seq.rfind(adapter);
  if (p != std::string::npos) {
    return static_cast<int>(p);
  }

  // 缓存子适配器集合与 AC 自动机，避免对每条 read 重复生成
  struct LocalCache {
    std::string key_adapter;
    int key_window = -1;
    int key_step = -1;
    std::vector<std::string> list;   // 子适配器列表（保留重复项与真实长度）
    ACMatcher ac;                     // AC 自动机
  };
  static thread_local LocalCache cache;

  if (cache.key_adapter != adapter || cache.key_window != window || cache.key_step != step) {
    cache.key_adapter = adapter;
    cache.key_window = window;
    cache.key_step = step;
    cache.list = strSubset(adapter, window, step);
    cache.ac.build(cache.list);
  }

  const int m = static_cast<int>(cache.list.size());
  if (m == 0) return -1;

  // 为每个子适配器索引记录最早/最晚出现位置（-1 表示未命中）
  std::vector<int> earliest(m, -1);
  std::vector<int> latest(m, -1);

  cache.ac.search(seq, [&](int idx, int pos){
    if (earliest[idx] == -1) earliest[idx] = pos;
    latest[idx] = pos;
  });

  // 组装 pos_vec，保持原始“按子适配器枚举（含重复项）”的统计语义
  std::vector<int> pos_vec;
  pos_vec.reserve(m);
  if (first) {
    for (int i = 0; i < m; ++i) {
      if (earliest[i] != -1) pos_vec.push_back(earliest[i]);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      if (latest[i] != -1) pos_vec.push_back(latest[i]);
    }
  }

  if (pos_vec.empty() || static_cast<int>(pos_vec.size()) < m / 2) {
    // Fallback: per-substring find/rfind to exactly mirror original behavior
    std::vector<int> pos_vec_fallback;
    pos_vec_fallback.reserve(m);
    for (const auto& s : cache.list) {
      size_t fp = first ? seq.find(s) : seq.rfind(s);
      if (fp != std::string::npos) pos_vec_fallback.push_back(static_cast<int>(fp));
    }
    if (pos_vec_fallback.empty() || static_cast<int>(pos_vec_fallback.size()) < m / 2) {
      return -1;
    }
    const int sum_f = std::accumulate(pos_vec_fallback.begin(), pos_vec_fallback.end(), 0);
    return sum_f / static_cast<int>(pos_vec_fallback.size());
  }
  const int sum = std::accumulate(pos_vec.begin(), pos_vec.end(), 0);
  return sum / static_cast<int>(pos_vec.size());
}

//' strSubset
 //'
 //' This function to subset a string in a slide window way
 //'
 //' @inheritParams strSubset
 //' @param str A string to be subset.
 //' @param window The size of the substring.
 //' @param step The distance between two substrings.
 //' @return A string vector inlcuding all substrings.
std::vector<std::string> strSubset(std::string str,const int window, const int step){
  std::vector<std::string> vec;
  int len = str.size();
  if(window >= len){
    vec.push_back(str);
  }
  else{
    int start = 0;
    int end = window;
    while(end < len){
      std::string sub = str.substr(start,window);
      vec.push_back(sub);
      start += step;
      end += step;
    }
    if(end != len){
      // 注意：这里的最后一个子串为 len-window+1，长度可能小于 window（与原逻辑保持一致）
      std::string sub = str.substr(len-window+1,window);
      vec.push_back(sub);
    }
  }
  return(vec);
}

//' polyADetect
 //'
 //' This function detect if polyA exists in the cDNA.
 //'
 //' @param seq A DNA seq string.
 //' @param bin The window to search for polyA.
 //' @param count The minimum threshold for the times that the base appears in the sequence.
 //' @param base The base to be searched, should be 'A' for polyA detection.
 //' @return A bool to indicate if the polyA exist.
bool polyADetect(const std::string& seq, int bin, int count, char base) {
 const int n = static_cast<int>(seq.size());
 if (bin <= 0 || count <= 0 || n < bin) return false;

 int bc = 0; // count of `base` in current window
 for (int i = 0; i < bin; ++i) bc += (seq[i] == base);

 if (bc >= count) return true;

 for (int i = bin; i < n; ++i) {
   bc += (seq[i] == base);
   bc -= (seq[i - bin] == base);
   if (bc >= count) return true;
 }
 return false;
}


//' polyARm
 //'
 //' This function trim the polyA in a cDNA sequence.
 //'
 //' @param seq A DNA seq string.
 //' @param polyA_len The maximum length of polyA to be preserved in the trimmed cDNA.
 //' @return A string as the trimmed cDNA.
size_t polyARm(std::string seq, const int polyA_len){
  if (polyA_len <= 0) return std::string::npos;
  std::string polyA(polyA_len, 'A');
  size_t pos = seq.rfind(polyA);
  return(pos);
}


//' baseCount
 //'
 //' This function count the time that a base appearing in a DNA seq.
 //'
 //' @param seq A DNA seq string.
 //' @param base A character.
 //' @return A int to indicate the time that this base appears.
// [[Rcpp::export]]
int baseCount(std::string seq, char base){
  int len = seq.size();
  int count = 0;
  for(int i = 0;i < len;i++){
    if(seq[i] == base){
      count += 1;
    }
  }
  return(count);
}

//' reverseComplement
 //'
 //' This function generate the reverse complement version for a DNA seq
 //'
 //' @param sequence A DNA seq string.
 //' @return A string as reverse complemented DNA.
std::string reverseComplement(const std::string& sequence) {
  const size_t n = sequence.size();
  std::string rc(n, '\0');

  for (size_t i = 0; i < n; ++i) {
    char base = sequence[i];
    char c;
    switch (base) {
      case 'A': c = 'T'; break;
      case 'T': c = 'A'; break;
      case 'G': c = 'C'; break;
      case 'C': c = 'G'; break;
      default:  c = base; break;
    }
    rc[n - 1 - i] = c;
  }
  return rc;
}

//' replicate
 //'
 //' This function generate strings with replicated patterns
 //'
 //' @param mode A string to be replicated.
 //' @param times An int to indicate the number of replicates.
 //' @return A string with replicated pattern.
std::string replicate(std::string mode,int times){
  std::string out = "";
  for(int i = 0;i < times;i++){
    out = out+mode;
  }
  return(out);
}
