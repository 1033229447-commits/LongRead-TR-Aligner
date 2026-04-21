"""
优化后的高级接口 - 集成 TRF 扫描、侧翼锚定与周期感知比对逻辑
"""
import os
import time
import subprocess
import re
from typing import List, Tuple, Dict, Any

from sequence_aligner import SequenceAligner
from file_utils import (load_sequences_from_fasta, write_fasta, 
                       export_alignment_text, export_sam, export_alignment_summary,
                       validate_sam_file)

class TRManager:
    def __init__(self, ref_seq: str, ref_path: str, params: dict):
        self.ref_seq = ref_seq
        self.ref_path = ref_path
        self.params = params
        self.tr_regions = self._run_trf_scanner()

    def _run_trf_scanner(self) -> List[Dict]:
        cmd = f"trf {self.ref_path} 2 7 7 80 10 50 500 -d -h"
        try:
            subprocess.run(cmd, shell=True, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            dat_file = f"{os.path.basename(self.ref_path)}.2.7.7.80.10.50.500.dat"
            
            regions = []
            if os.path.exists(dat_file):
                with open(dat_file, 'r') as f:
                    content = f.read()
                    pattern = re.compile(r"^(\d+)\s+(\d+)\s+(\d+)", re.MULTILINE)
                    for m in pattern.finditer(content):
                        regions.append({
                            'start': int(m.group(1)) - 1,
                            'end': int(m.group(2)),
                            'period': int(m.group(3))
                        })
                os.remove(dat_file)
            return regions
        except Exception as e:
            print(f"警告: TRF 扫描失败，将回退至标准比对模式。错误: {e}")
            return []

def align_sequences_from_files(query_fasta: str, reference_fasta: str, 
                             output_dir: str = None, threads: int = 1,
                             output_formats: List[str] = None,
                             **alignment_params) -> Dict[str, Any]:
    if output_formats is None:
        output_formats = ['fasta', 'sam', 'text', 'summary']
    
    sequences = load_sequences_from_fasta(query_fasta)
    ref_sequences = load_sequences_from_fasta(reference_fasta)
    
    if not ref_sequences or not sequences:
        raise ValueError("输入文件解析失败或为空")
    
    ref_id, ref_seq = ref_sequences[0]
    
    print(f"正在启动 TRF 扫描与周期分析 (参考序列长度: {len(ref_seq)})...")
    tr_manager = TRManager(ref_seq, reference_fasta, alignment_params)
    print(f"成功识别到 {len(tr_manager.tr_regions)} 个串联重复目标区域")

    alignment_params['tr_manager'] = tr_manager
    aligner = SequenceAligner(threads=threads, **alignment_params)
    
    start_time = time.time()
    
    if len(sequences) == 1:
        seq_id, seq_str = sequences[0]
        result = aligner.align_single(seq_str, ref_seq)
        result['sequence_id'] = seq_id
        result = _wrap_single_result(result, ref_seq, ref_id)
    else:
        result = aligner.align_multiple(sequences, ref_seq, ref_id)
    
    total_time = time.time() - start_time
    print(f"比对完成! 成功处理 {len(sequences)} 条 reads，总耗时: {total_time:.2f}s")
    
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
        print(f"正在保存结果到 {output_dir} ...")
        
        if 'multiple_alignment' not in result:
            result['multiple_alignment'] = True
            
        if 'sam' in output_formats:
            export_sam(result, os.path.join(output_dir, "alignments.sam"))
        if 'text' in output_formats:
            export_alignment_text(result, os.path.join(output_dir, "alignments.txt"))
        if 'summary' in output_formats:
            export_alignment_summary(result, os.path.join(output_dir, "summary.txt"))
            
    return result

def _wrap_single_result(result, ref_seq, ref_id):
    return {
        'reference_id': ref_id,
        'reference_length': len(ref_seq),
        'pairwise_results': [result],
        'total_time': 0
    }