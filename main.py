"""
优化后的主程序 - 支持 TRF 引导的长读长比对模式
"""
import argparse
import os
import sys
from alignment_interface import align_sequences_from_files

def main():
    parser = argparse.ArgumentParser(
        description="长读长比对工具 (TRF 引导优化版)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
优化说明:
1. 自动调用 TRF 扫描参考序列。
2. 使用侧翼序列 (Flanking) 锁定长读长中的重复区域坐标。
3. 动态调整打分矩阵，对周期倍数的空位 (Gap) 减免惩罚。
        """
    )
    
    # 路径参数
    parser.add_argument("--query", "-q", required=True, help="待比对的 Reads (FASTA)")
    parser.add_argument("--reference", "-r", required=True, help="参考基因组 (FASTA)")
    parser.add_argument("--output", "-o", default="alignment_results", help="输出目录")
    parser.add_argument("--threads", "-t", type=int, default=4, help="线程数")
    
    # 比对与 TR 优化参数
    parser.add_argument("--match", type=int, default=2, help="匹配得分")
    parser.add_argument("--mismatch", type=int, default=-4, help="不匹配惩罚")
    parser.add_argument("--gap-open", type=int, default=-10, help="空位开启惩罚")
    parser.add_argument("--gap-extend", type=int, default=-1, help="空位延伸惩罚")
    parser.add_argument("--flank-len", type=int, default=30, help="侧翼锚定长度")
    
    args = parser.parse_args()
    
    # 检查输入
    for f in [args.query, args.reference]:
        if not os.path.exists(f):
            print(f"错误: 找不到文件 {f}")
            return 1

    # 参数打包
    alignment_params = {
        'match_score': args.match,
        'mismatch_penalty': args.mismatch,
        'gap_open': args.gap_open,
        'gap_extend': args.gap_extend,
        'flank_len': args.flank_len,
        'use_tr_optimization': True
    }
    
    try:
        print(f"正在启动比对任务 [线程: {args.threads}]...")
        result = align_sequences_from_files(
            query_fasta=args.query,
            reference_fasta=args.reference,
            output_dir=args.output,
            threads=args.threads,
            **alignment_params
        )
        
        print(f"\n任务执行成功!")
        print(f"结果目录: {args.output}")
        return 0
        
    except Exception as e:
        print(f"致命错误: {e}")
        import traceback
        traceback.print_exc()
        return 1

if __name__ == "__main__":
    sys.exit(main())