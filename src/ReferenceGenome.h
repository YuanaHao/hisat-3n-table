#ifndef REFERENCE_GENOME_H
#define REFERENCE_GENOME_H

#include <string>
#include <vector>
#include <map>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <cctype>
#include <memory> 
#include <sstream>  
#include <algorithm> 
#include <cstdint>
#include <thread>
#include <mutex>
#include <atomic>
#include <vector>
#include <cstring>

#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

extern bool addedChrName;
extern bool removedChrName;

class ReferenceGenome {
public:
    std::map<std::shared_ptr<std::string>, std::string> chrom_data;
    std::vector<std::shared_ptr<std::string>> chrom_order;
    std::map<std::string, std::shared_ptr<std::string>> name_ptr_map;

private:
    std::mutex map_mutex_;

public:
    ReferenceGenome() {}

    std::shared_ptr<std::string> get_shared_name_ptr(const std::string& name) {
        std::lock_guard<std::mutex> lock(map_mutex_); 
        auto it = name_ptr_map.find(name);
        if (it != name_ptr_map.end()) {
            return it->second;
        }
        auto s_ptr = std::make_shared<std::string>(name);
        name_ptr_map[name] = s_ptr;
        return s_ptr;
    }

    void load(const std::string& filename, int num_threads = 1) {
        int fd = open(filename.c_str(), O_RDONLY);
        if (fd == -1) {
            throw std::runtime_error("Error: Cannot open reference file: " + filename);
        }

        struct stat sb;
        if (fstat(fd, &sb) == -1) {
            close(fd);
            throw std::runtime_error("Error: Cannot fstat reference file.");
        }
        size_t file_size = sb.st_size;

        if (file_size == 0) {
            close(fd);
            std::cout << "Reference file is empty." << std::endl;
            return;
        }

        char* file_data = (char*)mmap(NULL, file_size, PROT_READ, MAP_PRIVATE, fd, 0);
        if (file_data == MAP_FAILED) {
            close(fd);
            throw std::runtime_error("Error: Failed to mmap reference file.");
        }
        close(fd);

        std::vector<size_t> chrom_start_offsets;
        char* file_end = file_data + file_size;
        char* ptr = file_data;

        if (*ptr == '>') {
            chrom_start_offsets.push_back(0);
        }

        while (ptr < file_end && (ptr = (char*)memchr(ptr, '\n', file_end - ptr))) {
            ptr++;
            if (ptr < file_end && *ptr == '>') {
                chrom_start_offsets.push_back(ptr - file_data);
            }
        }
        
        chrom_start_offsets.push_back(file_size);

        size_t num_tasks = chrom_start_offsets.size() - 1;
        if (num_tasks == 0) {
            munmap(file_data, file_size);
            throw std::runtime_error("Error: No chromosomes found in FASTA file.");
        }

        std::vector<std::thread> workers;
        std::atomic<size_t> next_task_index(0);
        std::vector<std::pair<std::shared_ptr<std::string>, std::string>> results(num_tasks);

        int threads_to_launch = std::min((int)num_tasks, num_threads);

        for (int i = 0; i < threads_to_launch; ++i) {
            workers.emplace_back([&] {
                while (true) {
                    size_t task_id = next_task_index.fetch_add(1);
                    if (task_id >= num_tasks) {
                        break;
                    }

                    size_t start_offset = chrom_start_offsets[task_id];
                    size_t end_offset = chrom_start_offsets[task_id + 1];
                    char* chunk_start = file_data + start_offset;
                    char* chunk_end = file_data + end_offset;

                    char* name_ptr = chunk_start + 1; 
                    char* name_end = name_ptr;
                    while (name_end < chunk_end && *name_end != '\n' && *name_end != ' ' && *name_end != '\r') {
                        name_end++;
                    }
                    std::string chrom_name(name_ptr, name_end - name_ptr);

                    if (removedChrName) {
                        if (chrom_name.rfind("chr", 0) == 0) {
                            chrom_name = chrom_name.substr(3);
                        }
                    } else if (addedChrName) {
                        if (chrom_name.rfind("chr", 0) != 0) {
                            chrom_name = "chr" + chrom_name;
                        }
                    }

                    std::shared_ptr<std::string> chrom_ptr = get_shared_name_ptr(chrom_name);

                    char* seq_ptr = (char*)memchr(name_end, '\n', chunk_end - name_end);
                    if (!seq_ptr) {
                        seq_ptr = chunk_end;
                    }

                    std::string sequence;
                    sequence.reserve(chunk_end - seq_ptr);

                    for (++seq_ptr; seq_ptr < chunk_end; ++seq_ptr) {
                        char c = *seq_ptr;
                        if (c >= 'A' && c <= 'Z') {
                            sequence += c;
                        } else if (c >= 'a' && c <= 'z') {
                            sequence += (c - 32); // 'a'-'A' = 32
                        }
                    }
                    
                    results[task_id] = {chrom_ptr, std::move(sequence)};
                }
            });
        }

        for (auto& t : workers) {
            t.join();
        }

        for (auto& res : results) {
            if (chrom_data.find(res.first) == chrom_data.end()) {
                chrom_order.push_back(res.first);
                chrom_data[res.first] = std::move(res.second);
            } else {
                chrom_data[res.first].append(std::move(res.second));
            }
        }

        munmap(file_data, file_size);

        std::cout << "Reference loading complete. Loaded " << chrom_data.size() << " chromosomes." << std::endl;
    }

    char get_base(std::shared_ptr<std::string> chrom_name, uint64_t pos) {
        if (pos == 0) return 'N'; 
        
        auto it = chrom_data.find(chrom_name);
        if (it == chrom_data.end()) {
            return 'N'; 
        }

        const std::string& seq = it->second;
        if (pos > seq.length()) {
            return 'N'; 
        }

        return seq[pos - 1]; 
    }
};

#endif // REFERENCE_GENOME_H