#ifndef BUFFER_POOL_H
#define BUFFER_POOL_H

#include <iostream>
#include <vector>
#include <string>
#include <map>
#include <mutex>
#include <atomic>
#include <memory> 
#include <stdexcept>
#include <list>
#include <condition_variable>
#include <cassert>
#include <functional> 
#include "ReferenceGenome.h"
#include "alignment_3n_table.h" 

extern bool CG_only;
extern char convertFrom;
extern char convertFromComplement;


class uniqueID {
public:
    unsigned long long readNameID;
    bool isConverted;
    char quality;
    bool removed;
    uniqueID(unsigned long long InReadNameID, bool InIsConverted, char& InQual)
        : readNameID(InReadNameID), isConverted(InIsConverted), quality(InQual), removed(false) {}
};

class position_t {
public:
    std::shared_ptr<std::string> chromosome_ptr; 
    long long int location; 
    char strand;
    string convertedQualities;
    string unconvertedQualities;
    vector<uniqueID> uniqueIDs;

    void initialize() {
        chromosome_ptr = nullptr;
        location = -1;
        strand = '?';
        convertedQualities.clear();
        unconvertedQualities.clear();
        vector<uniqueID>().swap(uniqueIDs);
    }
    position_t() { initialize(); }
    bool empty() const {
        return convertedQualities.empty() && unconvertedQualities.empty();
    }
    void set(std::shared_ptr<std::string> inputChrPtr, long long int inputLoc) {
        chromosome_ptr = inputChrPtr;
        location = inputLoc; 
    }
    void set(char inputStrand) {
        strand = inputStrand;
    }
    int searchReadNameID(unsigned long long& readNameID, int start, int end) {
        if (uniqueIDs.empty()) return 0;
        if (start <= end) {
            int middle = (start + end) / 2;
            if (uniqueIDs[middle].readNameID == readNameID) return middle;
            if (uniqueIDs[middle].readNameID > readNameID) return searchReadNameID(readNameID, start, middle-1);
            return searchReadNameID(readNameID, middle+1, end);
        }
        return start; 
    }
    bool appendReadNameID(PosQuality& InBase, Alignment& InAlignment) {
        int idCount = uniqueIDs.size();
        if (idCount == 0 || InAlignment.readNameID > uniqueIDs.back().readNameID) {
            uniqueIDs.emplace_back(InAlignment.readNameID, InBase.converted, InBase.qual);
            return true;
        }
        int index = searchReadNameID(InAlignment.readNameID, 0, idCount);
        if (index < uniqueIDs.size() && uniqueIDs[index].readNameID == InAlignment.readNameID) {
            if (uniqueIDs[index].removed) return false;
            if (uniqueIDs[index].isConverted != InBase.converted) {
                uniqueIDs[index].removed = true;
                if (uniqueIDs[index].isConverted) {
                    for (int i = 0; i < convertedQualities.size(); i++) {
                        if (convertedQualities[i] == InBase.qual) {
                            convertedQualities.erase(convertedQualities.begin()+i);
                            return false;
                        }
                    }
                } else {
                    for (int i = 0; i < unconvertedQualities.size(); i++) {
                        if (unconvertedQualities[i] == InBase.qual) {
                            unconvertedQualities.erase(unconvertedQualities.begin()+i);
                            return false;
                        }
                    }
                }
            }
            return false;
        } else {
            uniqueIDs.emplace(uniqueIDs.begin()+index, InAlignment.readNameID, InBase.converted, InBase.qual);
            return true;
        }
    }
    void appendBase(PosQuality& input, Alignment& a) {
        if (appendReadNameID(input, a)) {
            if (input.converted) {
                convertedQualities += input.qual;
            } else {
                unconvertedQualities += input.qual;
            }
        }
    }
};


struct buffer_t {
    std::shared_ptr<std::string> name;  
    std::vector<position_t> data; 
    std::atomic<uint32_t> ref_cnt{0};  
    int id;                            
    uint64_t begin;                    
    uint64_t end;                      
    bool dirty_bit{false};             
    std::mutex block_mutex;            

    buffer_t(int id, size_t block_size) : id(id) {
        data.resize(block_size); 
        reset();
    }

    void reset() {
        name = nullptr;
        begin = 0;
        end = 0;
        dirty_bit = false;
        ref_cnt = 0;
        for (auto& pos : data) {
            pos.initialize();
        }
    }
};

class buffer_pool_t {
private:
    std::vector<std::unique_ptr<buffer_t>> pool_; 
    size_t pool_size_;
    size_t block_size_;
    ReferenceGenome* ref_genome_;
    std::ostream* output_file_;
    std::mutex pool_mutex_; 
    std::condition_variable victim_cv_; 

    std::map<std::pair<std::shared_ptr<std::string>, uint64_t>, int> page_table_;

    std::list<int> lru_list_;
    std::map<int, std::list<int>::iterator> lru_map_;

    std::vector<std::unique_ptr<std::mutex>> position_locks_;
    const size_t num_position_locks = 4096; 

    int find_victim(std::unique_lock<std::mutex>& lock) {
        // 1. 优先：寻找一个从未被使用过的空闲块
        //    (lru_map_ 跟踪所有“曾经”被使用过的块)
        if (lru_map_.size() < pool_size_) {
            for (int i = 0; i < pool_.size(); ++i) {
                // 如果在 lru_map_ 中找不到，说明它是一个新块
                if (lru_map_.find(i) == lru_map_.end()) {
                    // 确保它未被钉住（理论上它总是 0）
                    assert(pool_[i]->ref_cnt.load() == 0); 
                    return i;
                }
            }
        }

        // 2. 如果所有块都已被使用，则执行 LRU 替换
        while (true) {
            // (此循环现在只在所有块都被使用过后才会执行)
            for (auto it = lru_list_.rbegin(); it != lru_list_.rend(); ++it) {
                int victim_id = *it;
                if (pool_[victim_id]->ref_cnt.load() == 0) {
                    lru_list_.erase(lru_map_[victim_id]); // 从 LRU 列表中移除
                    lru_map_.erase(victim_id);       // 从 map 中移除
                    return victim_id;
                }
            }
            
            // 3. 如果所有块都被钉住，等待
            victim_cv_.wait(lock);
        }
    }

    void touch(int block_id) {
        if (lru_map_.count(block_id)) {
            lru_list_.erase(lru_map_[block_id]);
        }
        lru_list_.push_front(block_id);
        lru_map_[block_id] = lru_list_.begin();
    }

    void load_block(buffer_t* block, std::shared_ptr<std::string> chrom_name, uint64_t block_start_addr) {
        std::lock_guard<std::mutex> block_lock(block->block_mutex);
        block->reset();
        block->name = chrom_name;
        block->begin = block_start_addr;
        block->end = block_start_addr + block_size_;
        char lastBase = 'X'; 
        for (uint64_t i = 0; i < block_size_; ++i) {
            uint64_t current_pos = block_start_addr + i;
            position_t& pos = block->data[i];
            pos.set(chrom_name, current_pos); 
            char refBase = ref_genome_->get_base(chrom_name, current_pos);
            if (refBase == 'N') continue;
            if (CG_only) {
                if (lastBase == 'C' && refBase == 'G') {
                    pos.set('-');
                    if (i > 0) {
                        block->data[i-1].set('+');
                    }
                } 
            } else {
                if (refBase == convertFrom) {
                    pos.set('+');
                } else if (refBase == convertFromComplement) {
                    pos.set('-');
                }
            }
            lastBase = refBase;
        }
    }

    void output_block(buffer_t* block) {
        std::lock_guard<std::mutex> block_lock(block->block_mutex);
        if (!block->dirty_bit || !block->name) return;
        for (const auto& pos : block->data) {
            if (pos.empty() || pos.strand == '?') {
                continue;
            }
            static std::mutex output_mutex; 
            std::lock_guard<std::mutex> out_lock(output_mutex);
            *output_file_ << *(pos.chromosome_ptr) << '\t'
                            << to_string(pos.location) << '\t'
                            << pos.strand << '\t'
                            << pos.convertedQualities << '\t'
                            << to_string(pos.convertedQualities.size()) << '\t'
                            << pos.unconvertedQualities << '\t'
                            << to_string(pos.unconvertedQualities.size()) << '\n';
        }
        block->dirty_bit = false;
    }


public:
    buffer_pool_t(size_t pool_size, size_t block_size, ReferenceGenome* ref, std::ostream* out)
        : pool_size_(pool_size), 
          block_size_(block_size), 
          ref_genome_(ref), 
          output_file_(out)
    {
        position_locks_.resize(num_position_locks);
        for (size_t i = 0; i < num_position_locks; ++i) {
            position_locks_[i] = std::make_unique<std::mutex>();
        }
        for (size_t i = 0; i < pool_size_; ++i) {
            pool_.push_back(std::make_unique<buffer_t>(i, block_size_));
        }
    }

    ~buffer_pool_t() {
        flush_all();
    }

    void flush_all() {
        for (auto& block : pool_) {
            if (block->dirty_bit) {
                output_block(block.get());
            }
        }
    }

    position_t* deref(std::shared_ptr<std::string> chrom_name, uint64_t addr) {
        if (addr == 0) return nullptr; 
        uint64_t block_start_addr = (addr - 1) / block_size_ * block_size_ + 1;
        size_t block_offset = addr - block_start_addr;
        auto key = std::make_pair(chrom_name, block_start_addr);
        
        std::unique_lock<std::mutex> lock(pool_mutex_);
        
        if (page_table_.count(key)) {
            int block_id = page_table_[key];
            touch(block_id); 
            pool_[block_id]->ref_cnt++;
            lock.unlock();
            return &pool_[block_id]->data[block_offset];
        }

        int victim_id = find_victim(lock);
        buffer_t* victim_block = pool_[victim_id].get();
        
        if (victim_block->name) {
            page_table_.erase({victim_block->name, victim_block->begin});
        }
        
        lock.unlock();
        
        if (victim_block->dirty_bit) {
            output_block(victim_block); 
        }
        
        load_block(victim_block, chrom_name, block_start_addr); 
        
        lock.lock();
        victim_block->ref_cnt = 1; 
        page_table_[key] = victim_id;
        touch(victim_id);
        lock.unlock();
        
        return &pool_[victim_id]->data[block_offset];
    }

    void unpin(position_t* pos_ptr) {
        if (!pos_ptr || !pos_ptr->chromosome_ptr) return; 
        std::shared_ptr<std::string> chrom_name = pos_ptr->chromosome_ptr;
        uint64_t addr = pos_ptr->location;
        if (addr == 0) return;
        uint64_t block_start_addr = (addr - 1) / block_size_ * block_size_ + 1;
        auto key = std::make_pair(chrom_name, block_start_addr);
        
        std::lock_guard<std::mutex> lock(pool_mutex_);
        
        if (page_table_.count(key)) {
            int block_id = page_table_[key];
            pool_[block_id]->dirty_bit = true; 
            if (pool_[block_id]->ref_cnt.load() > 0) {
                 pool_[block_id]->ref_cnt--;
                 if (pool_[block_id]->ref_cnt.load() == 0) {
                    victim_cv_.notify_one();
                 }
            }
        } else {
             std::cerr << "Warning: unpin failed to find block for " << *chrom_name << ":" << addr << std::endl;
        }
    }

    std::mutex& get_lock_for_position(position_t* pos) {
        size_t hash = std::hash<position_t*>{}(pos);
        return *position_locks_[hash % num_position_locks];
    }
};

#endif // BUFFER_POOL_H