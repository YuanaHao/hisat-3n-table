#include <iostream>
#include <getopt.h>
#include <string>
#include <vector>
#include <thread>
#include <mutex>
#include <memory>
#include <fstream>
#include <stdexcept>
#include <sstream> 
#include <chrono>
#include "ReferenceGenome.h"
#include "BufferPool.h"
#include "alignment_3n_table.h"

using namespace std;

string alignmentFileName;
bool standardInMode = false;
string refFileName;
string outputFileName;
bool uniqueOnly = false;
bool multipleOnly = false;
bool CG_only = false;
int nThreads = 1;
long long int loadingBlockSize = 65536; 
char convertFrom = '0';
char convertTo = '0';
char convertFromComplement;
char convertToComplement;
bool addedChrName = false;
bool removedChrName = false;
ReferenceGenome ref_genome;
buffer_pool_t* buffer_pool = nullptr;
std::mutex sam_file_mutex; 
std::istream* alignmentFile = &cin;
std::ofstream tableFile;
std::ostream* outputFile = &cout;


/**
 * @brief 打印两个时间点之间的耗时
 * @param start 起始时间
 * @param end 结束时间
 * @param step_name 环节名称
 */
void print_elapsed(const std::chrono::high_resolution_clock::time_point& start, 
                   const std::chrono::high_resolution_clock::time_point& end, 
                   const std::string& step_name) {
    // 使用毫秒计算，然后转为浮点数秒
    auto duration_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "[PROFILE] " << step_name << " took: " 
              << duration_ms / 1000.0 << " seconds." << std::endl;
}


bool fileExist (string& filename) {
    ifstream file(filename);
    return file.good();
}
enum { ARG_ADDED_CHRNAME = 256, ARG_REMOVED_CHRNAME };
static const char *short_options = "a:r:o:b:umcp:h"; 
static struct option long_options[] {
                {"alignments",  required_argument, 0, 'a'},
                {"ref",  required_argument, 0, 'r'},
                {"output-name", required_argument, 0, 'o'},
                {"base-change", required_argument, 0, 'b'},
                {"unique-only", no_argument, 0, 'u'},
                {"multiple-only", no_argument, 0, 'm'},
                {"CG-only", no_argument, 0, 'c'},
                {"threads", required_argument, 0, 'p'},
                {"added-chrname", no_argument, 0, ARG_ADDED_CHRNAME },
                {"removed-chrname", no_argument, 0, ARG_REMOVED_CHRNAME },
                {"help", no_argument, 0, 'h'},
                {0, 0, 0, 0}
        };
static void printHelp(ostream& out) {
    out << "hisat-3n-table (rewritten) developed by Yun (Leo) Zhang, optimized based on PDF" << endl;
    out << "Usage:" << endl
        << "hisat-3n-table [options]* --alignments <alignmentFile> --ref <refFile> --output-name <outputFile> --base-change <char1,char2>" << endl
        << "  <alignmentFile>           SORTED SAM filename. Please enter '-' for standard input." << endl
        << "  <refFile>                 reference file (should be FASTA format)." << endl
        << "  <outputFile>              file name to save the 3n table (tsv format). By default, alignments are written to the “standard out” or “stdout” filehandle (i.e. the console)." << endl
        << "  <chr1,chr2>               the char1 is the nucleotide converted from, the char2 is the nucleotide converted to." << endl;
    out << "Options (defaults in parentheses):" << endl
        << " Input:" << endl
        << "  -u/--unique-only          only count the base which is in unique mapped reads." << endl
        << "  -m/--multiple-only        only count the base which is in multiple mapped reads." << endl
        << "  -c/--CG-only              only count CG and ignore CH in reference." << endl
        << "  --added-chrname           please add this option if you use --add-chrname during HISAT-3N alignment." << endl
        << "  --removed-chrname         please add this option if you use --remove-chrname during HISAT-3N alignment." << endl
        << "  -p/--threads <int>        number of threads to launch (1)." << endl
        << "  -h/--help                 print this usage message." << endl;
}
static void parseOption(int next_option, const char *optarg) {
    switch (next_option) {
        case 'a': {
            alignmentFileName = optarg;
            if (alignmentFileName == "-") {
                standardInMode = true;
            } else if (!fileExist(alignmentFileName)) {
                cerr << "The alignment file is not exist." << endl;
                throw (1);
            }
            break;
        }
        case 'r': {
            refFileName = optarg;
            if (!fileExist(refFileName)) {
                cerr << "reference (FASTA) file is not exist." << endl;
                throw (1);
            }
            break;
        }
        case 'o': outputFileName = optarg; break;
        case 'b': {
            string arg = optarg;
            if (arg.size() != 3 || arg[1] != ',') {
                cerr << "Error: expected 2 comma-separated "
                     << "arguments to --base-change option (e.g. C,T), got " << arg << endl;
                throw 1;
            }
            convertFrom = toupper(arg.front());
            convertTo = toupper(arg.back());
            break;
        }
        case 'u': uniqueOnly = true; break;
        case 'm': multipleOnly = true; break;
        case 'c': CG_only = true; break;
        case 'h': printHelp(cerr); throw 0;
        case 'p': {
            nThreads = stoi(optarg);
            if (nThreads < 1) nThreads = 1;
            break;
        }
        case ARG_ADDED_CHRNAME: addedChrName = true; break;
        case ARG_REMOVED_CHRNAME: removedChrName = true; break;
        default: printHelp(cerr); throw 1;
    }
}
static void parseOptions(int argc, const char **argv) {
    int option_index = 0;
    int next_option;
    while (true) {
        next_option = getopt_long(argc, const_cast<char **>(argv), short_options,
                                  long_options, &option_index);
        if (next_option == -1)
            break;
        parseOption(next_option, optarg);
    }
    if (refFileName.empty() || alignmentFileName.empty()) {
        cerr << "No reference or SAM file specified!" << endl;
        printHelp(cerr);
        throw 1;
    }
    if (CG_only) {
        if (convertFrom != 'C' || convertTo != 'T') {
            cerr << "Warning! You are using CG-only mode. The the --base-change option is set to: C,T" << endl;
            convertFrom = 'C';
            convertTo = 'T';
        }
    }
    if (convertFrom == '0' || convertTo == '0') {
        cerr << "the --base-change argument is required." << endl;
        throw 1;
    }
    if(removedChrName && addedChrName) {
        cerr << "Error: --removed-chrname and --added-chrname cannot be used at the same time" << endl;
        throw 1;
    }
    convertFromComplement = asc2dnacomp[convertFrom];
    convertToComplement = asc2dnacomp[convertTo];
}


void worker_main(int thread_id) {
    string line;
    Alignment newAlignment;
    std::shared_ptr<std::string> last_chrom_ptr = nullptr;

    while (true) {
        // 1. 并行读取 SAM 文件
        {
            std::lock_guard<std::mutex> lock(sam_file_mutex);
            if (!std::getline(*alignmentFile, line)) {
                break; // 文件结束
            }
        }

        if (line.empty() || line.front() == '@') {
            continue;
        }

        // 2. 解析
        newAlignment.parse(&line);

        if (!newAlignment.mapped) {
            continue;
        }

        // 3. 获取染色体名称的共享指针
        std::shared_ptr<std::string> chrom_ptr;
        if (last_chrom_ptr && *last_chrom_ptr == newAlignment.chromosome) {
            chrom_ptr = last_chrom_ptr;
        } else {
            chrom_ptr = ref_genome.get_shared_name_ptr(newAlignment.chromosome);
            last_chrom_ptr = chrom_ptr;
        }
        
        // 4. 遍历所有碱基
        for (auto& b : newAlignment.bases) {
            if (b.remove) continue;

            long long int target_pos = newAlignment.location + b.refPos;
            if (target_pos <= 0) continue;

            // 5. Deref
            position_t* pos = buffer_pool->deref(chrom_ptr, target_pos);
            
            if (!pos) {
                continue;
            }

            // 6. Append
            if (pos->strand != '?') { 
                std::lock_guard<std::mutex> lock(buffer_pool->get_lock_for_position(pos));
                pos->appendBase(b, newAlignment); 
            }
            
            // 7. 立即 Unpin
            buffer_pool->unpin(pos);
        }
    }
}


int hisat_3n_table() {
    
    auto t_start = std::chrono::high_resolution_clock::now();

    // 1. 预处理参考基因组
    cout << "Loading and preprocessing reference genome..." << endl;
    ref_genome.load(refFileName, nThreads);
    cout << "Reference processing complete." << endl;
    
    auto t_load_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_start, t_load_end, "Reference Loading");

    // 2. 初始化缓冲池
    size_t num_blocks = 256; 
    size_t block_size = loadingBlockSize; 
    if (block_size == 0) {
        cerr << "Warning: loadingBlockSize is 0. Defaulting to 65,536." << endl;
        block_size = 65536;
        loadingBlockSize = 65536; 
    }
    size_t block_size_kb = block_size / 1024; 
    cout << "Initializing Buffer Pool (" << num_blocks << " blocks, " 
         << (block_size_kb > 1024 ? block_size_kb/1024 : block_size_kb)
         << (block_size_kb > 1024 ? " MB" : " KB") << " per block)..." << endl;
    size_t pos_size = 128; 
    size_t total_mem_mb = (num_blocks * block_size * pos_size) / (1024 * 1024);
    cout << "Estimated max memory usage: ~" << total_mem_mb << " MB" << endl;
    buffer_pool = new buffer_pool_t(num_blocks, block_size, &ref_genome, outputFile);

    auto t_pool_init_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_load_end, t_pool_init_end, "Buffer Pool Init");

    // 3. 准备输入和输出流
    ifstream inputFile;
    if (!standardInMode) {
        inputFile.open(alignmentFileName, ios_base::in);
        alignmentFile = &inputFile;
    }
    if (!outputFileName.empty()) {
        tableFile.open(outputFileName, ios_base::out);
        outputFile = &tableFile;
    }
    *outputFile << "ref\tpos\tstrand\tconvertedBaseQualities\tconvertedBaseCount\tunconvertedBaseQualities\tunconvertedBaseCount\n";

    auto t_header_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_pool_init_end, t_header_end, "File Init & Header Write");

    // 4. 启动工作线程
    cout << "Starting " << nThreads << " worker threads..." << endl;
    vector<thread> workers;
    for (int i = 0; i < nThreads; i++) {
        workers.push_back(thread(worker_main, i));
    }

    // 5. 等待所有线程完成
    for (int i = 0; i < nThreads; i++) {
        workers[i].join();
    }
    cout << "All workers finished." << endl;

    auto t_workers_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_header_end, t_workers_end, "Worker Thread Processing");

    // 6. 清理
    cout << "Flushing remaining data..." << endl;
    buffer_pool->flush_all();

    auto t_flush_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_workers_end, t_flush_end, "Final Buffer Flush");

    delete buffer_pool;
    if (!standardInMode) {
        inputFile.close();
    }
    if (!outputFileName.empty()) {
        tableFile.close();
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_start, t_end, "Total hisat_3n_table execution");

    return 0;
}

int main(int argc, const char** argv) {
    auto t_main_start = std::chrono::high_resolution_clock::now();
    int ret = 0;
    try {
        auto t_parse_start = std::chrono::high_resolution_clock::now();
        parseOptions(argc, argv);
        auto t_parse_end = std::chrono::high_resolution_clock::now();
        print_elapsed(t_parse_start, t_parse_end, "Option Parsing");

        ret = hisat_3n_table();

    } catch(std::exception& e) {
        cerr << "Error: Encountered exception: '" << e.what() << "'" << endl;
        cerr << "Command: ";
        for(int i = 0; i < argc; i++) cerr << argv[i] << " ";
        cerr << endl;
        return 1;
    } catch(int e) {
        if (e != 0) {
            cerr << "Error: Encountered internal HISAT-3N exception (#" << e << ")" << endl;
            cerr << "Command: ";
            for(int i = 0; i < argc; i++) cerr << argv[i] << " ";
            cerr << endl;
        }
        return e;
    }

    auto t_main_end = std::chrono::high_resolution_clock::now();
    print_elapsed(t_main_start, t_main_end, "Total Program Runtime");
    
    return ret;
}