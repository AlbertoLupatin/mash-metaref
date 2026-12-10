// Copyright © 2015, Battelle National Biodefense Institute (BNBI);
// all rights reserved. Authored by: Brian Ondov, Todd Treangen,
// Sergey Koren, and Adam Phillippy
//
// See the LICENSE.txt file included with this software for license information.

#include "CommandDistance.h"
#include "Sketch.h"
#include <iostream>
#include <zlib.h>
#include "ThreadPool.h"
#include "sketchParameterSetup.h"
#include <math.h>
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <string>
#include <vector>

#ifdef USE_BOOST
    #include <boost/math/distributions/binomial.hpp>
    using namespace::boost::math;
#else
    #include <gsl/gsl_cdf.h>
#endif

using namespace::std;

namespace mash {

// ---------------------------------------------------------------------------------------------
// Inverted-index evaluation of `mash dist` (MetaRef patch, 2026-10).
//
// compareSketches() walks the two sorted hash lists in a merge and counts, among the first
// `sketchSize` elements of their union, the hashes the two lists share ("common"), and sets
// denom = min(sketchSize, |A u B|). Everything mash prints is a function of (common, denom) and
// the two genome lengths only.
//
// For a shared hash h at position a in the query list and b in the reference list, its position
// in the sorted union is a + b - (number of shared hashes below h). The merge counts h iff that
// position is < sketchSize. So scanning the query's hashes in increasing order and looking each
// one up in an index of the reference sketches gives, for every reference at once, exactly the
// merge's `common`, and |A n B| gives denom. Pairs that share no hash (the vast majority against
// a whole catalogue of centroids) cost nothing at all instead of a 10,000-step merge.
//
// The per-pair tail (distance, p-value, pass flags) is the original code, unchanged, in
// finishCompare(); output order and formatting are untouched. Set MASH_DIST_NO_INDEX=1 to force
// the original pairwise merge.
// ---------------------------------------------------------------------------------------------

struct RefHashIndex
{
    uint64_t mask = 0;
    std::vector<uint64_t> keys;     // slot -> hash
    std::vector<uint32_t> offsets;  // slot -> first posting
    std::vector<uint32_t> counts;   // slot -> number of postings (0 = empty slot)
    std::vector<uint32_t> postRef;  // posting -> reference index
    std::vector<uint32_t> postPos;  // posting -> position of the hash in that reference's sorted list
    std::vector<uint32_t> refSizes; // reference index -> number of hashes
};

static const RefHashIndex * g_refIndex = 0;
static bool g_tableText = false;

static inline uint64_t hashAsU64(const HashList & list, int index, bool use64)
{
    hash_u h = list.at(index);
    return use64 ? h.hash64 : (uint64_t)h.hash32;
}

static RefHashIndex * buildRefHashIndex(const Sketch & sketchRef, bool use64)
{
    struct Entry { uint64_t hash; uint32_t ref; uint32_t pos; };
    std::vector<Entry> entries;
    uint64_t total = 0;
    for ( uint64_t r = 0; r < sketchRef.getReferenceCount(); r++ )
    {
        total += sketchRef.getReference(r).hashesSorted.size();
    }
    if ( total >= 0xffffffffULL ) return 0;
    entries.reserve(total);

    RefHashIndex * index = new RefHashIndex();
    index->refSizes.resize(sketchRef.getReferenceCount());
    for ( uint64_t r = 0; r < sketchRef.getReferenceCount(); r++ )
    {
        const HashList & hl = sketchRef.getReference(r).hashesSorted;
        index->refSizes[r] = hl.size();
        for ( int p = 0; p < hl.size(); p++ )
        {
            entries.push_back({hashAsU64(hl, p, use64), (uint32_t)r, (uint32_t)p});
        }
    }
    std::sort(entries.begin(), entries.end(), [](const Entry & x, const Entry & y)
    {
        return x.hash < y.hash || (x.hash == y.hash && x.ref < y.ref);
    });

    uint64_t unique = 0;
    for ( uint64_t e = 0; e < entries.size(); e++ )
    {
        if ( e == 0 || entries[e].hash != entries[e - 1].hash ) unique++;
    }
    uint64_t cap = 1;
    while ( cap < 2 * unique + 1 ) cap <<= 1;
    index->mask = cap - 1;
    index->keys.assign(cap, 0);
    index->offsets.assign(cap, 0);
    index->counts.assign(cap, 0);
    index->postRef.resize(entries.size());
    index->postPos.resize(entries.size());

    uint64_t e = 0;
    while ( e < entries.size() )
    {
        uint64_t f = e;
        while ( f < entries.size() && entries[f].hash == entries[e].hash ) f++;
        uint64_t slot = entries[e].hash & index->mask;
        while ( index->counts[slot] != 0 ) slot = (slot + 1) & index->mask;
        index->keys[slot] = entries[e].hash;
        index->offsets[slot] = e;
        index->counts[slot] = f - e;
        for ( uint64_t g = e; g < f; g++ )
        {
            index->postRef[g] = entries[g].ref;
            index->postPos[g] = entries[g].pos;
        }
        e = f;
    }
    return index;
}

CommandDistance::CommandDistance()
: Command()
{
    name = "dist";
    summary = "Estimate the distance of query sequences to references.";
    description = "Estimate the distance of each query sequence to the reference. Both the reference and queries can be fasta or fastq, gzipped or not, or Mash sketch files (.msh) with matching k-mer sizes. Query files can also be files of file names (see -l). Whole files are compared by default (see -i). The output fields are [reference-ID, query-ID, distance, p-value, shared-hashes].";
    argumentString = "<reference> <query> [<query>] ...";
    
    useOption("help");
    addOption("list", Option(Option::Boolean, "l", "Input", "List input. Lines in each <query> specify paths to sequence files, one per line. The reference file is not affected.", ""));
    addOption("table", Option(Option::Boolean, "t", "Output", "Table output (will not report p-values, but fields will be blank if they do not meet the p-value threshold).", ""));
    //addOption("log", Option(Option::Boolean, "L", "Output", "Log scale distances and divide by k-mer size to provide a better analog to phylogenetic distance. The special case of zero shared min-hashes will result in a distance of 1.", ""));
    addOption("pvalue", Option(Option::Number, "v", "Output", "Maximum p-value to report.", "1.0", 0., 1.));
    addOption("distance", Option(Option::Number, "d", "Output", "Maximum distance to report.", "1.0", 0., 1.));
    addOption("comment", Option(Option::Boolean, "C", "Output", "Show comment fields with reference/query names (denoted with ':').", "1.0", 0., 1.));
    useSketchOptions();
}

int CommandDistance::run() const
{
    if ( arguments.size() < 2 || options.at("help").active )
    {
        print();
        return 0;
    }
    
    int threads = options.at("threads").getArgumentAsNumber();
    bool list = options.at("list").active;
    bool table = options.at("table").active;
    bool comment = options.at("comment").active;
    //bool log = options.at("log").active;
    double pValueMax = options.at("pvalue").getArgumentAsNumber();
    double distanceMax = options.at("distance").getArgumentAsNumber();
    
    Sketch::Parameters parameters;
    
    if ( sketchParameterSetup(parameters, *(Command *)this) )
    {
    	return 1;
    }
    
    Sketch sketchRef;
    
    uint64_t lengthMax;
    double randomChance;
    int kMin;
    string lengthMaxName;
    int warningCount = 0;
    
    const string & fileReference = arguments[0];
    
    bool isSketch = hasSuffix(fileReference, suffixSketch);
    
    if ( isSketch )
    {
        if ( options.at("kmer").active )
        {
            cerr << "ERROR: The option -" << options.at("kmer").identifier << " cannot be used when a sketch is provided; it is inherited from the sketch." << endl;
            return 1;
        }
        
        if ( options.at("noncanonical").active )
        {
            cerr << "ERROR: The option -" << options.at("noncanonical").identifier << " cannot be used when a sketch is provided; it is inherited from the sketch." << endl;
            return 1;
        }
        
        if ( options.at("protein").active )
        {
            cerr << "ERROR: The option -" << options.at("protein").identifier << " cannot be used when a sketch is provided; it is inherited from the sketch." << endl;
            return 1;
        }
        
        if ( options.at("alphabet").active )
        {
            cerr << "ERROR: The option -" << options.at("alphabet").identifier << " cannot be used when a sketch is provided; it is inherited from the sketch." << endl;
            return 1;
        }
    }
    else
    {
        cerr << "Sketching " << fileReference << " (provide sketch file made with \"mash sketch\" to skip)...";
    }
    
    vector<string> refArgVector;
    refArgVector.push_back(fileReference);
    
    //cerr << "Sketch for " << fileReference << " not found or out of date; creating..." << endl;
    
    sketchRef.initFromFiles(refArgVector, parameters);
    
    double lengthThreshold = (parameters.warning * sketchRef.getKmerSpace()) / (1. - parameters.warning);
    
    if ( isSketch )
    {
        if ( options.at("sketchSize").active )
        {
            if ( parameters.reads && parameters.minHashesPerWindow != sketchRef.getMinHashesPerWindow() )
            {
                cerr << "ERROR: The sketch size must match the reference when using a bloom filter (leave this option out to inherit from the reference sketch)." << endl;
                return 1;
            }
        }
        
        parameters.minHashesPerWindow = sketchRef.getMinHashesPerWindow();
        parameters.kmerSize = sketchRef.getKmerSize();
        parameters.noncanonical = sketchRef.getNoncanonical();
        parameters.preserveCase = sketchRef.getPreserveCase();
        parameters.seed = sketchRef.getHashSeed();
        
        string alphabet;
        sketchRef.getAlphabetAsString(alphabet);
        setAlphabetFromString(parameters, alphabet.c_str());
    }
    else
    {
        for ( uint64_t i = 0; i < sketchRef.getReferenceCount(); i++ )
        {
            uint64_t length = sketchRef.getReference(i).length;
        
            if ( length > lengthThreshold )
            {
                if ( warningCount == 0 || length > lengthMax )
                {
                    lengthMax = length;
                    lengthMaxName = sketchRef.getReference(i).name;
                    randomChance = sketchRef.getRandomKmerChance(i);
                    kMin = sketchRef.getMinKmerSize(i);
                }
            
                warningCount++;
            }
        }
    
        cerr << "done.\n";
    }
    
    if ( table )
    {
        cout << "#query";
        
        for ( int i = 0; i < sketchRef.getReferenceCount(); i++ )
        {
            cout << '\t' << sketchRef.getReference(i).name;
        }
        
        cout << endl;
    }
    
    ThreadPool<CompareInput, CompareOutput> threadPool(compare, threads);
    
    vector<string> queryFiles;
    
    for ( int i = 1; i < arguments.size(); i++ )
    {
        if ( list )
        {
            splitFile(arguments[i], queryFiles);
        }
        else
        {
            queryFiles.push_back(arguments[i]);
        }
    }
    
    Sketch sketchQuery;
    
    sketchQuery.initFromFiles(queryFiles, parameters, 0, true);
    
    uint64_t pairCount = sketchRef.getReferenceCount() * sketchQuery.getReferenceCount();
    uint64_t pairsPerThread = pairCount / parameters.parallelism;
    
    if ( pairsPerThread == 0 )
    {
    	pairsPerThread = 1;
    }
    
    static uint64_t maxPairsPerThread = 0x1000;
    
    if ( pairsPerThread > maxPairsPerThread )
    {
        pairsPerThread = maxPairsPerThread;
    }
    
    RefHashIndex * refIndex = 0;
    
    if ( getenv("MASH_DIST_NO_INDEX") == 0 && sketchRef.getReferenceCount() > 0 && sketchRef.getReferenceCount() < 0xffffffffULL )
    {
        // Both lists are compared as one width in compareSketches (the reference's); only index
        // when every sketch agrees on it, otherwise keep the original path.
        bool use64 = sketchRef.getReference(0).hashesSorted.get64();
        bool uniform = true;
        
        for ( uint64_t r = 0; r < sketchRef.getReferenceCount() && uniform; r++ )
        {
            uniform = sketchRef.getReference(r).hashesSorted.get64() == use64;
        }
        
        for ( uint64_t q = 0; q < sketchQuery.getReferenceCount() && uniform; q++ )
        {
            uniform = sketchQuery.getReference(q).hashesSorted.get64() == use64;
        }
        
        if ( uniform )
        {
            refIndex = buildRefHashIndex(sketchRef, use64);
        }
    }
    
    if ( refIndex != 0 )
    {
        // Whole query rows per work unit, so each row's index scan is done once. Output order is
        // fixed by the submission order below, not by the chunk size.
        uint64_t rows = pairsPerThread / sketchRef.getReferenceCount();
        
        if ( rows == 0 )
        {
            rows = 1;
        }
        
        pairsPerThread = rows * sketchRef.getReferenceCount();
        g_refIndex = refIndex;
        g_tableText = table;
    }
    
    uint64_t iFloor = pairsPerThread / sketchRef.getReferenceCount();
    uint64_t iMod = pairsPerThread % sketchRef.getReferenceCount();
    
    for ( uint64_t i = 0, j = 0; i < sketchQuery.getReferenceCount(); i += iFloor, j += iMod )
    {
        if ( j >= sketchRef.getReferenceCount() )
        {
            if ( i == sketchQuery.getReferenceCount() - 1 )
            {
                break;
            }
            
            i++;
            j -= sketchRef.getReferenceCount();
        }
        
        threadPool.runWhenThreadAvailable(new CompareInput(sketchRef, sketchQuery, j, i, pairsPerThread, parameters, distanceMax, pValueMax));
        
        while ( threadPool.outputAvailable() )
        {
            writeOutput(threadPool.popOutputWhenAvailable(), table, comment);
        }
    }
    
    while ( threadPool.running() )
    {
        writeOutput(threadPool.popOutputWhenAvailable(), table, comment);
    }
    
    if ( warningCount > 0 && ! parameters.reads )
    {
    	warnKmerSize(parameters, *this, lengthMax, lengthMaxName, randomChance, kMin, warningCount);
    }
    
    g_refIndex = 0;
    g_tableText = false;
    delete refIndex;
    
    return 0;
}

// `cout << double` with the stream's default state (mash never changes precision, floatfield or
// locale) is specified as printf "%.6g" in the C locale, i.e. "%g". Table cells are written through
// a buffer with exactly that conversion; the common value 1 (no shared hash) skips snprintf.
static inline void appendTableDistance(std::string & line, double distance)
{
    if ( distance == 1. )
    {
        line += '1';
        return;
    }
    
    char buffer[32];
    int n = snprintf(buffer, sizeof(buffer), "%g", distance);
    line.append(buffer, n);
}

void CommandDistance::writeOutput(CompareOutput * output, bool table, bool comment) const
{
    uint64_t i = output->indexQuery;
    uint64_t j = output->indexRef;
    
    if ( output->hasText )
    {
        cout.write(output->text.data(), output->text.size());
        delete output;
        return;
    }
    
    if ( table && getenv("MASH_DIST_NO_INDEX") == 0 )
    {
        std::string line;
        
        for ( uint64_t k = 0; k < output->pairCount && i < output->sketchQuery.getReferenceCount(); k++ )
        {
            const CompareOutput::PairOutput * pair = &output->pairs[k];
            
            if ( j == 0 )
            {
                line += output->sketchQuery.getReference(i).name;
            }
            
            line += '\t';
            
            if ( pair->pass )
            {
                appendTableDistance(line, pair->distance);
            }
            
            j++;
            
            if ( j == output->sketchRef.getReferenceCount() )
            {
                line += '\n';
                j = 0;
                i++;
            }
        }
        
        cout.write(line.data(), line.size());
        delete output;
        return;
    }
    
    for ( uint64_t k = 0; k < output->pairCount && i < output->sketchQuery.getReferenceCount(); k++ )
    {
        const CompareOutput::PairOutput * pair = &output->pairs[k];
        
        if ( table && j == 0 )
        {
            cout << output->sketchQuery.getReference(i).name;
        }
        
        if ( table )
        {
            cout << '\t';
    
            if ( pair->pass )
            {
                cout << pair->distance;
            }
        }
        else if ( pair->pass )
        {
            cout << output->sketchRef.getReference(j).name;
            
            if ( comment )
            {
                cout << ':' << output->sketchRef.getReference(j).comment;
            }
            
            cout << '\t' << output->sketchQuery.getReference(i).name;
            
            if ( comment )
            {
                cout << ':' << output->sketchQuery.getReference(i).comment;
            }
            
            cout << '\t' << pair->distance << '\t' << pair->pValue << '\t' << pair->numer << '/' << pair->denom << endl;
        }
    
        j++;
        
        if ( j == output->sketchRef.getReferenceCount() )
        {
            if ( table )
            {
                cout << endl;
            }
            
            j = 0;
            i++;
        }
    }
    
    delete output;
}

CommandDistance::CompareOutput * compare(CommandDistance::CompareInput * input)
{
    const Sketch & sketchRef = input->sketchRef;
    const Sketch & sketchQuery = input->sketchQuery;
    
    CommandDistance::CompareOutput * output = new CommandDistance::CompareOutput(input->sketchRef, input->sketchQuery, input->indexRef, input->indexQuery, input->pairCount);
    
    uint64_t sketchSize = sketchQuery.getMinHashesPerWindow() < sketchRef.getMinHashesPerWindow() ?
        sketchQuery.getMinHashesPerWindow() :
        sketchRef.getMinHashesPerWindow();
    
    uint64_t i = input->indexQuery;
    uint64_t j = input->indexRef;
    
    const RefHashIndex * index = g_refIndex;
    uint64_t refCount = sketchRef.getReferenceCount();
    
    if ( index != 0 && j == 0 && input->pairCount % refCount == 0 )
    {
        std::vector<uint32_t> common(refCount);
        std::vector<uint32_t> shared(refCount);
        uint64_t k = 0;
        
        for ( uint64_t row = 0; row < input->pairCount / refCount && i < sketchQuery.getReferenceCount(); row++, i++ )
        {
            const Sketch::Reference & refQry = sketchQuery.getReference(i);
            const HashList & hl = refQry.hashesSorted;
            bool use64 = hl.get64();
            std::fill(common.begin(), common.end(), 0);
            std::fill(shared.begin(), shared.end(), 0);
            
            for ( int a = 0; a < hl.size(); a++ )
            {
                uint64_t h = hashAsU64(hl, a, use64);
                uint64_t slot = h & index->mask;
                
                while ( index->counts[slot] != 0 && index->keys[slot] != h )
                {
                    slot = (slot + 1) & index->mask;
                }
                
                uint32_t n = index->counts[slot];
                
                if ( n == 0 )
                {
                    continue;
                }
                
                uint32_t off = index->offsets[slot];
                
                for ( uint32_t e = off; e < off + n; e++ )
                {
                    uint32_t r = index->postRef[e];
                    // position of h in the sorted union of the two lists
                    uint64_t unionPos = (uint64_t)a + index->postPos[e] - shared[r];
                    
                    if ( unionPos < sketchSize )
                    {
                        common[r]++;
                    }
                    
                    shared[r]++;
                }
            }
            
            for ( uint64_t r = 0; r < refCount; r++, k++ )
            {
                uint64_t unionSize = (uint64_t)hl.size() + index->refSizes[r] - shared[r];
                uint64_t denom = unionSize < sketchSize ? unionSize : sketchSize;
                finishCompare(&output->pairs[k], common[r], denom, sketchRef.getReference(r).length, refQry.length, sketchRef.getKmerSize(), sketchRef.getKmerSpace(), input->maxDistance, input->maxPValue);
            }
        }
        
        if ( g_tableText )
        {
            // Same bytes writeOutput's table branch would produce for these whole rows.
            std::string & line = output->text;
            uint64_t row = input->indexQuery;
            uint64_t col = 0;
            
            for ( uint64_t kk = 0; kk < k; kk++ )
            {
                const CommandDistance::CompareOutput::PairOutput * pair = &output->pairs[kk];
                
                if ( col == 0 )
                {
                    line += sketchQuery.getReference(row).name;
                }
                
                line += '\t';
                
                if ( pair->pass )
                {
                    appendTableDistance(line, pair->distance);
                }
                
                col++;
                
                if ( col == refCount )
                {
                    line += '\n';
                    col = 0;
                    row++;
                }
            }
            
            output->hasText = true;
        }
        
        return output;
    }
    
    for ( uint64_t k = 0; k < input->pairCount && i < sketchQuery.getReferenceCount(); k++ )
    {
        compareSketches(&output->pairs[k], sketchRef.getReference(j), sketchQuery.getReference(i), sketchSize, sketchRef.getKmerSize(), sketchRef.getKmerSpace(), input->maxDistance, input->maxPValue);
        
        j++;
        
        if ( j == sketchRef.getReferenceCount() )
        {
            j = 0;
            i++;
        }
    }
    
    return output;
}

void compareSketches(CommandDistance::CompareOutput::PairOutput * output, const Sketch::Reference & refRef, const Sketch::Reference & refQry, uint64_t sketchSize, int kmerSize, double kmerSpace, double maxDistance, double maxPValue)
{
    uint64_t i = 0;
    uint64_t j = 0;
    uint64_t common = 0;
    uint64_t denom = 0;
    const HashList & hashesSortedRef = refRef.hashesSorted;
    const HashList & hashesSortedQry = refQry.hashesSorted;
    
    output->pass = false;
    
    while ( denom < sketchSize && i < hashesSortedRef.size() && j < hashesSortedQry.size() )
    {
        if ( hashLessThan(hashesSortedRef.at(i), hashesSortedQry.at(j), hashesSortedRef.get64()) )
        {
            i++;
        }
        else if ( hashLessThan(hashesSortedQry.at(j), hashesSortedRef.at(i), hashesSortedRef.get64()) )
        {
            j++;
        }
        else
        {
            i++;
            j++;
            common++;
        }
        
        denom++;
    }
    
    if ( denom < sketchSize )
    {
        // complete the union operation if possible
        
        if ( i < hashesSortedRef.size() )
        {
            denom += hashesSortedRef.size() - i;
        }
        
        if ( j < hashesSortedQry.size() )
        {
            denom += hashesSortedQry.size() - j;
        }
        
        if ( denom > sketchSize )
        {
            denom = sketchSize;
        }
    }
    
    finishCompare(output, common, denom, refRef.length, refQry.length, kmerSize, kmerSpace, maxDistance, maxPValue);
}

void finishCompare(CommandDistance::CompareOutput::PairOutput * output, uint64_t common, uint64_t denom, uint64_t lengthRef, uint64_t lengthQuery, int kmerSize, double kmerSpace, double maxDistance, double maxPValue)
{
    output->pass = false;
    
    double distance;
    double jaccard = double(common) / denom;
    
    if ( common == denom ) // avoid -0
    {
        distance = 0;
    }
    else if ( common == 0 ) // avoid inf
    {
        distance = 1.;
    }
    else
    {
        //distance = log(double(common + 1) / (denom + 1)) / log(1. / (denom + 1));
        distance = -log(2 * jaccard / (1. + jaccard)) / kmerSize;
        
        if ( distance > 1 )
        {
        	distance = 1;
        }
    }
    
    if ( maxDistance >= 0 && distance > maxDistance )
    {
        return;
    }
    
    output->numer = common;
    output->denom = denom;
    output->distance = distance;
    output->pValue = pValue(common, lengthRef, lengthQuery, kmerSpace, denom);
    
    if ( maxPValue >= 0 && output->pValue > maxPValue )
    {
        return;
    }
    
    output->pass = true;
}

double pValue(uint64_t x, uint64_t lengthRef, uint64_t lengthQuery, double kmerSpace, uint64_t sketchSize)
{
    if ( x == 0 )
    {
        return 1.;
    }
    
    double pX = 1. / (1. + kmerSpace / lengthRef);
    double pY = 1. / (1. + kmerSpace / lengthQuery);
    
    double r = pX * pY / (pX + pY - pX * pY);
    
    //double M = (double)kmerSpace * (pX + pY) / (1. + r);
    
    //return gsl_cdf_hypergeometric_Q(x - 1, r * M, M - r * M, sketchSize);
    
#ifdef USE_BOOST
    return cdf(complement(binomial(sketchSize, r), x - 1));
#else
    return gsl_cdf_binomial_Q(x - 1, r, sketchSize);
#endif
}

} // namespace mash
