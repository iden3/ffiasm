#ifndef BINFILE_UTILS_H
#define BINFILE_UTILS_H
#include <cstdint>
#include <string>
#include <map>
#include <vector>
#include <memory>

namespace BinFileUtils
{

    class BinFile
    {

        void *addr;
        uint64_t size;
        uint64_t pos;

        class Section
        {
            void *start;
            uint64_t size;

        public:
            friend BinFile;
            Section(void *_start, uint64_t _size) : start(_start), size(_size){};
        };

        std::map<int, std::vector<Section>> sections;
        std::string type;
        uint32_t version;

        Section *readingSection;

    public:
        BinFile(void *data, uint64_t size, std::string type, uint32_t maxVersion);
        BinFile(std::string fileName, std::string type, uint32_t maxVersion);

        ~BinFile();

        void *getSetcionData(uint32_t sectionId, uint32_t sectionPos = 0);

        void startReadSection(uint32_t sectionId, uint32_t setionPos = 0);
        void endReadSection(bool check = true);

        void *getSectionData(uint32_t sectionId, uint32_t sectionPos = 0);
        uint64_t getSectionSize(uint32_t sectionId, uint32_t sectionPos = 0);

        uint32_t readU32LE();
        uint64_t readU64LE();

        void *read(uint64_t l);
    };

    std::unique_ptr<BinFile> openExisting(std::string filename, std::string type, uint32_t maxVersion);
}

#endif // BINFILE_UTILS_H