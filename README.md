# HISAT-3N-Table

这是对 [hisat-3n-table](https://github.com/asc-rna/hisat-3n-table) 工具的优化重构版本。本工具主要用于处理 HISAT-3N 的比对结果，生成用于后续分析的统计表格（3N table）。

通过引入数据库级别的内存管理和并发控制技术，我们在保持结果完全一致的前提下，将处理速度提升了 **4 倍**。

## 性能对比

在相同的硬件环境下对标准数据集进行测试，结果如下：

| 版本 | 运行时间 | 提升倍数 |
| :--- | :--- | :--- |
| **THU Baseline** | 12.78s | 1x |
| **本仓库优化版** | **3.18s** | **~4.02x** |

## 核心优化技术

本项目并未止步于简单的逻辑优化，而是彻底重构了核心数据处理流程，实现了以下关键技术：

1.  **自定义缓冲池管理 (Buffer Pool Manager):**
    *   摒弃了原本简单的内存分配方式，实现了一个基于 **LRU (Least Recently Used)** 替换策略的缓冲池 (`BufferPool.h`)。
    *   将基因组数据分页管理，有效降低了内存碎片和操作系统的缺页中断（Page Fault）开销。
2.  **细粒度并发控制 (Fine-Grained Locking):**
    *   使用分片互斥锁 (`position_locks`) 代替全局大锁。
    *   通过对基因组位置进行哈希分片，允许在多线程环境下同时更新不同区域的统计数据，极大减少了线程竞争。
3.  **零拷贝 I/O (Memory-Mapped I/O):**
    *   在读取巨大的参考基因组（FASTA）文件时，使用 `mmap` 技术替代传统的文件流读取，显著减少了 I/O 耗时。
4.  **智能指针与内存优化:**
    *   大量使用 `std::shared_ptr` 管理染色体名称字符串，避免了数百万次比对记录中的冗余字符串拷贝。

## 环境要求

*   **操作系统:** Linux 或 macOS (依赖 POSIX 标准头文件 `<sys/mman.h>`, `<unistd.h>`)
*   **编译器:** 支持 C++11 或更高版本的编译器 (如 GCC, Clang)
*   **内存:** 建议 8GB 以上 (取决于参考基因组大小和配置的缓冲池大小)

## 编译说明

直接使用 `g++` 进行编译（确保开启 `-O3` 优化选项）：

```bash
g++ -std=c++14 -O3 -pthread hisat_3n_table.cpp -o hisat-3n-table
```

## 使用指南

本程序的命令行参数与原始版本保持兼容。

```bash
./hisat-3n-table --alignments <alignmentFile> --ref <refFile> --output-name <outputFile> --base-change <char1,char2> [options]
```

### 必需参数

*   `--alignments` (`-a`): 已排序的 SAM 文件路径。如果通过管道输入，请使用 `-`。
*   `--ref` (`-r`): 参考基因组文件 (FASTA 格式)。
*   `--output-name` (`-o`): 输出文件路径 (TSV 格式)。如果不指定，默认输出到标准输出 (stdout)。
*   `--base-change` (`-b`): 碱基转化类型，格式为 `原始碱基,转化碱基`。
    *   例如：BS-seq (亚硫酸氢盐测序) 应使用 `C,T`。

### 可选参数

*   `--threads` (`-p`): 线程数 (默认: 1)。**建议设置为 4 或更高以获得最佳性能。**
*   `--unique-only` (`-u`): 仅统计唯一比对 (uniquely mapped) 的 reads。
*   `--multiple-only` (`-m`): 仅统计多重比对 (multi-mapped) 的 reads。
*   `--CG-only` (`-c`): 仅统计 CG 位点，忽略 CH 位点 (需配合 `-b C,T` 使用)。
*   `--added-chrname`: 如果在 HISAT-3N 比对时使用了 `--add-chrname`，请添加此选项。
*   `--removed-chrname`: 如果在 HISAT-3N 比对时使用了 `--remove-chrname`，请添加此选项。

### 运行示例

使用 8 个线程处理 BS-seq 数据：

```bash
./hisat-3n-table \
  -p 8 \
  --alignments aligned_data.sam \
  --ref hg38.fa \
  --base-change C,T \
  --output-name output_table.tsv
```

## 关于 HISAT-3N

HISAT-3N (Hierarchical Indexing for Spliced Alignment of Transcripts - 3 Nucleotides) 是一款专为核苷酸转化测序技术设计的超快、内存高效的序列比对工具。

HISAT-3N 的索引包含两个 HISAT2 索引，内存占用极低：对于人类基因组，标准 3N 索引仅需 9 GB，重复 3N 索引需 10.5 GB。重复 3N 索引能够以标准索引 3 倍的速度将一条 read 比对到数千个位置。

HISAT-3N 基于对 RNA 测序技术进行了特别优化的 HISAT2 开发，支持链特异性（strand-specific）和非链特异性 reads。它可以用于任何基于碱基转化的测序数据，包括但不限于：
*   **BS-seq** (Bisulfite sequencing)
*   **SLAM-seq**
*   **scBS-seq** / **scSLAM-seq**
*   **TAPS**

更多信息请访问 HISAT-3N 官方网站或代码库。

## 版权与致谢

*   **优化作者:** Hao Yuan
*   **原始项目:** [asc-rna/hisat-3n-table](https://github.com/asc-rna/hisat-3n-table)
*   **HISAT-3N 核心算法:** [Daehwan Kim Lab](https://github.com/DaehwanKimLab/hisat-3n)

本项目旨在学术交流与性能优化，遵循开源协议发布。