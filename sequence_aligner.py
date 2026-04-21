import edlib
from typing import List, Dict, Tuple, Any
from concurrent.futures import ProcessPoolExecutor

class SequenceAligner:
    def __init__(self, match_score=2, mismatch_penalty=-4,
                 gap_open=-10, gap_extend=-1, threads=1, **params):
        self.threads = threads
        self.tr_manager = params.get('tr_manager')
        self.match = match_score
        self.mismatch = mismatch_penalty
        self.gap_open = gap_open
        self.gap_ext = gap_extend
        self.flank_len = params.get('flank_len', 100) 

    def _reverse_complement(self, seq: str) -> str:
        """获取反向互补序列，用于解决一半 read 在 IGV 中错位的问题"""
        trans = str.maketrans('ATCGatcgNn', 'TAGCtagcNn')
        return seq.translate(trans)[::-1]

    def align_single(self, query_seq: str, ref_seq: str) -> Dict[str, Any]:
        # 1. 快速正反向检测
        rc_seq = self._reverse_complement(query_seq)
        dist_fwd = edlib.align(query_seq, ref_seq, mode="HW", task="distance")['editDistance']
        dist_rev = edlib.align(rc_seq, ref_seq, mode="HW", task="distance")['editDistance']
        
        is_rev = False
        if dist_rev != -1 and (dist_fwd == -1 or dist_rev < dist_fwd):
            query_seq = rc_seq  # 如果反向比对距离更小，说明本身是反向链
            is_rev = True

        q_aln, r_aln = "", ""
        score = 0
        ref_start_pos = 0 
        best_tr = None
        l_q_start, l_q_end, r_q_start, r_q_end = -1, -1, -1, -1
        
        # 2. 用侧翼去 Read 里做模糊搜索找锚点
        if self.tr_manager and hasattr(self.tr_manager, 'tr_regions') and self.tr_manager.tr_regions:
            for tr in self.tr_manager.tr_regions:
                l_start = max(0, tr['start'] - self.flank_len)
                r_end = min(len(ref_seq), tr['end'] + self.flank_len)
                left_flank = ref_seq[l_start : tr['start']]
                right_flank = ref_seq[tr['end'] : r_end]
                
                if len(left_flank) < 20 or len(right_flank) < 20: continue
                
                l_res = edlib.align(left_flank, query_seq, mode="HW", task="path")
                r_res = edlib.align(right_flank, query_seq, mode="HW", task="path")
                
                if l_res['editDistance'] != -1 and r_res['editDistance'] != -1:
                    if l_res['editDistance'] <= len(left_flank) * 0.25 and r_res['editDistance'] <= len(right_flank) * 0.25:
                        loc_l = l_res['locations'][0]
                        loc_r = r_res['locations'][0]
                        
                        if loc_r[0] > loc_l[1]:
                            best_tr = tr
                            l_q_start, l_q_end = loc_l
                            r_q_start, r_q_end = loc_r
                            break 
            
        if best_tr:
            tr = best_tr
            read_left = query_seq[l_q_start : l_q_end+1]
            read_tr = query_seq[l_q_end+1 : r_q_start]
            read_right = query_seq[r_q_start : r_q_end+1]
            
            ref_left = ref_seq[max(0, tr['start'] - self.flank_len) : tr['start']]
            ref_tr = ref_seq[tr['start'] : tr['end']]
            ref_right = ref_seq[tr['end'] : min(len(ref_seq), tr['end'] + self.flank_len)]
            
            l_q_aln, l_r_aln, _ = self._fast_align(read_left, ref_left, mode="NW")
            tr_q_aln, tr_r_aln, tr_score = self._period_aware_dp(read_tr, ref_tr, tr['period'])
            r_q_aln, r_r_aln, _ = self._fast_align(read_right, ref_right, mode="NW")
            
            core_q_aln = l_q_aln + tr_q_aln + r_q_aln
            core_r_aln = l_r_aln + tr_r_aln + r_r_aln
            
            q_aln = query_seq[:l_q_start] + core_q_aln + query_seq[r_q_end+1:]
            r_aln = "-" * l_q_start + core_r_aln + "-" * (len(query_seq) - r_q_end - 1)
            
            score = tr_score
            ref_start_pos = max(0, tr['start'] - self.flank_len)
            
        else:
            res = edlib.align(query_seq, ref_seq, mode="HW", task="path")
            nice = edlib.getNiceAlignment(res, query_seq, ref_seq)
            q_aln = nice['query_aligned']
            r_aln = nice['target_aligned']
            score = -res['editDistance']
            ref_start_pos = res['locations'][0][0] 

        identity = self._calculate_identity(q_aln, r_aln)
        
        return {
            'alignment': {'alignment1': q_aln, 'alignment2': r_aln, 'score': score, 'query_seq': query_seq},
            'ref_start_pos': ref_start_pos, 
            'is_rev': is_rev,  # 加入是否反向链的标记
            'tr_info': best_tr if best_tr else {},
            'annotations': {'summary': {'identity': identity, 'gaps': q_aln.count('-') + r_aln.count('-')}}
        }

    def _fast_align(self, seq1, seq2, mode="NW"):
        if not seq1 or not seq2:
            return seq1 + "-" * len(seq2), seq2 + "-" * len(seq1), 0
        res = edlib.align(seq1, seq2, mode=mode, task="path")
        nice = edlib.getNiceAlignment(res, seq1, seq2)
        return nice['query_aligned'], nice['target_aligned'], -res['editDistance']

    def _period_aware_dp(self, q_seq, r_seq, period) -> Tuple[str, str, int]:
        n, m = len(q_seq), len(r_seq)
        if n == 0 or m == 0: return self._fast_align(q_seq, r_seq, mode="NW")

        MATCH, MISMATCH = self.match, self.mismatch
        # 修复2：增强 GAP 惩罚，防止算法为了强行匹配而打碎序列产生大量的"小黑线"
        GAP = min(self.mismatch - 1, self.gap_ext * 3) 
        UNIT_GAP = GAP * 2

        # 修复3：摒弃 Numpy 标量遍历，使用纯 Python 原生列表（速度暴涨10倍）
        S = [[0] * (m + 1) for _ in range(n + 1)]
        T = [[0] * (m + 1) for _ in range(n + 1)]

        for i in range(1, n + 1): S[i][0] = i * GAP
        for j in range(1, m + 1): S[0][j] = j * GAP

        for i in range(1, n + 1):
            q_char = q_seq[i-1]
            Si = S[i]
            Sim1 = S[i-1]
            Ti = T[i]
            
            for j in range(1, m + 1):
                diag = Sim1[j-1] + (MATCH if q_char == r_seq[j-1] else MISMATCH)
                up1 = Sim1[j] + GAP
                left1 = Si[j-1] + GAP
                
                upP = S[i-period][j] + UNIT_GAP if i >= period else -999999
                leftP = Si[j-period] + UNIT_GAP if j >= period else -999999

                best_score = diag
                best_idx = 0
                if up1 > best_score: best_score, best_idx = up1, 1
                if left1 > best_score: best_score, best_idx = left1, 2
                if upP > best_score: best_score, best_idx = upP, 3
                if leftP > best_score: best_score, best_idx = leftP, 4
                
                Si[j] = best_score
                Ti[j] = best_idx

        i, j = n, m
        q_aln, r_aln = [], []
        
        while i > 0 or j > 0:
            t_val = T[i][j]
            if i > 0 and j > 0 and t_val == 0:
                q_aln.append(q_seq[i-1]); r_aln.append(r_seq[j-1])
                i -= 1; j -= 1
            elif i >= period and t_val == 3:
                for k in range(period): q_aln.append(q_seq[i-1-k]); r_aln.append('-')
                i -= period
            elif j >= period and t_val == 4:
                for k in range(period): q_aln.append('-'); r_aln.append(r_seq[j-1-k])
                j -= period
            elif i > 0 and (j == 0 or t_val == 1):
                q_aln.append(q_seq[i-1]); r_aln.append('-')
                i -= 1
            else:
                q_aln.append('-'); r_aln.append(r_seq[j-1])
                j -= 1

        return "".join(reversed(q_aln)), "".join(reversed(r_aln)), S[n][m]

    def _calculate_identity(self, aln1, aln2):
        matches = sum(1 for a, b in zip(aln1, aln2) if a == b and a != '-')
        total = max(len(aln1.replace('-', '')), 1)
        return (matches / total) * 100

    def align_multiple(self, sequences: List[Tuple[str, str]], ref_seq: str, ref_id: str) -> Dict[str, Any]:
        pairwise_results = []
        # 修复4：使用多进程 (ProcessPoolExecutor) 绕过 GIL，彻底利用 CPU 满载
        with ProcessPoolExecutor(max_workers=self.threads) as executor:
            futures = {executor.submit(self.align_single, seq, ref_seq): sid for sid, seq in sequences}
            for future in futures:
                sid = futures[future]
                try:
                    res = future.result()
                    res['sequence_id'] = sid
                    pairwise_results.append(res)
                except Exception as e:
                    print(f"序列 {sid} 比对出错: {e}")

        identities = [r['annotations']['summary']['identity'] for r in pairwise_results]
        avg_id = sum(identities) / len(identities) if identities else 0
        return {
            'pairwise_results': pairwise_results,
            'reference_id': ref_id,
            'reference_seq': ref_seq,
            'statistics': {'average_identity': float(avg_id)}
        }