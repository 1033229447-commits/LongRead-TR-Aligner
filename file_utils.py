"""
文件格式处理工具 - 针对 TRF 引导比对优化的版本
支持正确的 Soft-clipping(S) 以及周期感知 SAM 标签
"""
from Bio import SeqIO
from typing import List, Tuple, Dict, Any
import os

def load_sequences_from_fasta(file_path: str) -> List[Tuple[str, str]]:
    sequences = []
    if not os.path.exists(file_path): return []
    for record in SeqIO.parse(file_path, "fasta"):
        sequences.append((record.id, str(record.seq)))
    return sequences

def write_fasta(file_path: str, sequences: List[Tuple[str, str]]) -> str:
    with open(file_path, 'w') as f:
        for seq_id, sequence in sequences:
            f.write(f">{seq_id}\n")
            for i in range(0, len(sequence), 60):
                f.write(f"{sequence[i:i+60]}\n")
    return file_path

def export_sam(multiple_result: Dict[str, Any], output_file: str) -> str:
    if 'multiple_alignment' not in multiple_result or not multiple_result['pairwise_results']:
        return ""
    
    with open(output_file, 'w') as f:
        f.write("@HD\tVN:1.0\tSO:unsorted\n")
        ref_id = multiple_result.get('reference_id', 'reference')
        ref_seq = multiple_result.get('reference_seq', '')
        f.write(f"@SQ\tSN:{ref_id}\tLN:{max(1, len(ref_seq))}\n")
        f.write("@PG\tID:sequence_aligner_trf\tVN:2.0\tCL:trf_aware_alignment\n")
        
        valid_count = 0
        for result in multiple_result['pairwise_results']:
            seq_id = result.get('sequence_id', 'query')
            alignment = result['alignment']
            q_aln = alignment['alignment1']
            r_aln = alignment['alignment2']
            ref_start_pos = result.get('ref_start_pos', 0)
            
            pos, cigar, mapped_query = _calculate_sam_mapping(q_aln, r_aln, ref_start_pos)
            if pos == 0 or not mapped_query: continue
            
            identity = result.get('annotations', {}).get('summary', {}).get('identity', 0)
            mapq = min(60, max(0, int(identity * 0.6)))
            qual = "I" * len(mapped_query)
            
            # 关键改进：让 IGV 识别序列的反向互补形态
            flag = 16 if result.get('is_rev', False) else 0
            
            f.write(f"{seq_id}\t{flag}\t{ref_id}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t{mapped_query}\t{qual}")
            f.write(f"\tNM:i:{_calculate_edit_dist(mapped_query, r_aln)}")
            f.write(f"\tAS:i:{int(alignment.get('score', 0))}")
            
            if 'tr_info' in result and result['tr_info']:
                f.write(f"\tXP:i:{result['tr_info'].get('period', 0)}")
            f.write("\n")
            valid_count += 1
            
    print(f"成功导出 {valid_count} 条记录至 SAM (包含 S 截断与增强标签)")
    return output_file

def _calculate_sam_mapping(q_aln: str, r_aln: str, ref_start_pos: int) -> Tuple[int, str, str]:
    if not q_aln or not r_aln or len(q_aln) != len(r_aln): return 0, "*", ""
    
    q_idx = 0
    leading_s = 0
    while q_idx < len(q_aln) and r_aln[q_idx] == '-':
        leading_s += 1
        q_idx += 1
        
    trailing_s = 0
    while len(q_aln) > q_idx and r_aln[-1 - trailing_s] == '-':
        trailing_s += 1
        
    end_idx = len(q_aln) - trailing_s
    
    cigar_ops = []
    mapped_bases = []
    
    if leading_s > 0:
        cigar_ops.append(f"{leading_s}S")
        mapped_bases.append(q_aln[:leading_s].replace('-', ''))

    match_len, ins_len, del_len = 0, 0, 0
    for i in range(q_idx, end_idx):
        q, r = q_aln[i], r_aln[i]
        if q != '-' and r != '-': 
            if ins_len > 0: cigar_ops.append(f"{ins_len}I"); ins_len = 0
            if del_len > 0: cigar_ops.append(f"{del_len}D"); del_len = 0
            match_len += 1
            mapped_bases.append(q)
        elif q != '-' and r == '-': 
            if match_len > 0: cigar_ops.append(f"{match_len}M"); match_len = 0
            if del_len > 0: cigar_ops.append(f"{del_len}D"); del_len = 0
            ins_len += 1
            mapped_bases.append(q)
        elif q == '-' and r != '-': 
            if match_len > 0: cigar_ops.append(f"{match_len}M"); match_len = 0
            if ins_len > 0: cigar_ops.append(f"{ins_len}I"); ins_len = 0
            del_len += 1
            
    if match_len > 0: cigar_ops.append(f"{match_len}M")
    if ins_len > 0: cigar_ops.append(f"{ins_len}I")
    if del_len > 0: cigar_ops.append(f"{del_len}D")

    if trailing_s > 0:
        cigar_ops.append(f"{trailing_s}S")
        mapped_bases.append(q_aln[-trailing_s:].replace('-', ''))

    cigar = "".join(cigar_ops)
    pos = ref_start_pos + 1 
    
    return pos, cigar, "".join(mapped_bases)

def _calculate_edit_dist(q_seq: str, r_aln: str) -> int:
    r_seq = r_aln.replace('-', '')
    dist = abs(len(q_seq) - len(r_seq))
    for a, b in zip(q_seq[:min(len(q_seq), len(r_seq))], r_seq[:min(len(q_seq), len(r_seq))]):
        if a != b: dist += 1
    return dist

def validate_sam_file(sam_file: str) -> bool:
    if not os.path.exists(sam_file): return False
    try:
        with open(sam_file, 'r') as f:
            lines = f.readlines()
            has_sq = any(l.startswith('@SQ') for l in lines)
            has_records = any(not l.startswith('@') and len(l.split('\t')) >= 11 for l in lines)
            return has_sq and has_records
    except: return False

def export_alignment_summary(result: Dict[str, Any], output_file: str):
    stats = result.get('statistics', {})
    with open(output_file, 'w') as f:
        f.write("比对分析摘要 (TRF 优化版)\n" + "="*30 + "\n")
        f.write(f"参考 ID: {result.get('reference_id')}\n")
        f.write(f"平均相似度: {stats.get('average_identity', 0):.2f}%\n")

def export_alignment_text(result: Dict[str, Any], output_file: str):
    with open(output_file, 'w') as f:
        for r in result['pairwise_results']:
            f.write(f"ID: {r.get('sequence_id')}\n")
            f.write(f"Q: {r['alignment']['alignment1'][:100]}...\n")
            f.write(f"R: {r['alignment']['alignment2'][:100]}...\n\n")