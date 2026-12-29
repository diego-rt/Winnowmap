#include <stdlib.h>
#include <assert.h>
#if defined(WIN32) || defined(_WIN32)
#include <io.h> // for open(2)
#else
#include <unistd.h>
#endif
#include <fcntl.h>
#include <stdio.h>
#define __STDC_FORMAT_MACROS
#include <inttypes.h>
#define __STDC_LIMIT_MACROS
#include "kthread.h"
#include "bseq.h"
#include "minimap.h"
#include "mmpriv.h"
#include "kvec.h"
#include "khash.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <limits>
#include <vector>
#include <errno.h>
#include <stdarg.h>
#include <sys/stat.h>

#define idx_hash(a) ((a)>>1)
#define idx_eq(a, b) ((a)>>1 == (b)>>1)
KHASH_INIT(idx, uint64_t, uint64_t, 1, idx_hash, idx_eq)
typedef khash_t(idx) idxhash_t;

KHASH_MAP_INIT_STR(str, uint32_t)

#define kroundup64(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, (x)|=(x)>>32, ++(x))

typedef struct mm_idx_bucket_s {
	mm128_v a;   // (minimizer, position) array
	int32_t n;   // size of the _p_ array
	uint64_t *p; // position array for minimizers appearing >1 times
	void *h;     // hash table indexing _p_ and minimizers appearing once
} mm_idx_bucket_t;

// expose the bit table of the bloom filter
class down_filter_t : public bloom_filter
{
public:
	down_filter_t(const bloom_parameters &p) : bloom_filter(p) {}
	unsigned char *bits() { return bit_table_.data(); }
	uint64_t n_bytes() const { return bit_table_.size(); }
	uint64_t n_bits() const { return table_size_; }
	uint64_t seed() const { return random_seed_; }
	uint64_t n_hash() const { return salt_.size(); }
	void set_count(uint64_t n) { inserted_element_count_ = n; }
};

typedef struct {
	int32_t st, en, max; // max is not used for now
	int32_t score:30, strand:2;
} mm_idx_intv1_t;

typedef struct mm_idx_intv_s {
	int32_t n, m;
	mm_idx_intv1_t *a;
} mm_idx_intv_t;

mm_idx_t *mm_idx_init(int w, int k, int b, int flag)
{
	mm_idx_t *mi;
	if (k*2 < b) b = k * 2;
	if (w < 1) w = 1;
	mi = (mm_idx_t*)calloc(1, sizeof(mm_idx_t));
	mi->w = w, mi->k = k, mi->b = b, mi->flag = flag;
	mi->B = (mm_idx_bucket_t*)calloc(1<<b, sizeof(mm_idx_bucket_t));
	if (!(mm_dbg_flag & 1)) mi->km = km_init();
	return mi;
}

void mm_idx_destroy(mm_idx_t *mi)
{
	uint32_t i;
	if (mi == 0) return;
	if (mi->h) kh_destroy(str, (khash_t(str)*)mi->h);
	if (mi->B) {
		for (i = 0; i < 1U<<mi->b; ++i) {
			free(mi->B[i].p);
			free(mi->B[i].a.a);
			kh_destroy(idx, (idxhash_t*)mi->B[i].h);
		}
	}
	if (mi->I) {
		for (i = 0; i < mi->n_seq; ++i)
			free(mi->I[i].a);
		free(mi->I);
	}
	if (!mi->km) {
		for (i = 0; i < mi->n_seq; ++i)
			free(mi->seq[i].name);
		free(mi->seq);
	} else km_destroy(mi->km);
	delete mi->downFilter;
	free(mi->B); free(mi->S); free(mi);
}

const uint64_t *mm_idx_get(const mm_idx_t *mi, uint64_t minier, int *n)
{
	int mask = (1<<mi->b) - 1;
	khint_t k;
	mm_idx_bucket_t *b = &mi->B[minier&mask];
	idxhash_t *h = (idxhash_t*)b->h;
	*n = 0;
	if (h == 0) return 0;
	k = kh_get(idx, h, minier>>mi->b<<1);
	if (k == kh_end(h)) return 0;
	if (kh_key(h, k)&1) { // special casing when there is only one k-mer
		*n = 1;
		return &kh_val(h, k);
	} else {
		*n = (uint32_t)kh_val(h, k);
		return &b->p[kh_val(h, k)>>32];
	}
}

void mm_idx_stat(const mm_idx_t *mi)
{
	int n = 0, n1 = 0;
	uint32_t i;
	uint64_t sum = 0, len = 0;
	fprintf(stderr, "[M::%s] kmer size: %d; skip: %d; is_hpc: %d; #seq: %d\n", __func__, mi->k, mi->w, mi->flag&MM_I_HPC, mi->n_seq);
	if (mi->w < 25) //display a warning if user adjusted window size is too low
		fprintf(stderr, "[M::%s] warning: setting a lower window size (-w) can increase runtime and memory\n", __func__);
	for (i = 0; i < mi->n_seq; ++i)
		len += mi->seq[i].len;
	for (i = 0; i < 1U<<mi->b; ++i)
		if (mi->B[i].h) n += kh_size((idxhash_t*)mi->B[i].h);
	for (i = 0; i < 1U<<mi->b; ++i) {
		idxhash_t *h = (idxhash_t*)mi->B[i].h;
		khint_t k;
		if (h == 0) continue;
		for (k = 0; k < kh_end(h); ++k)
			if (kh_exist(h, k)) {
				sum += kh_key(h, k)&1? 1 : (uint32_t)kh_val(h, k);
				if (kh_key(h, k)&1) ++n1;
			}
	}
	fprintf(stderr, "[M::%s::%.3f*%.2f] distinct minimizers: %d (%.2f%% are singletons); average occurrences: %.3lf; average spacing: %.3lf\n",
			__func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), n, 100.0*n1/n, (double)sum / n, (double)len / sum);
}

int mm_idx_index_name(mm_idx_t *mi)
{
	khash_t(str) *h;
	uint32_t i;
	int has_dup = 0, absent;
	if (mi->h) return 0;
	h = kh_init(str);
	for (i = 0; i < mi->n_seq; ++i) {
		khint_t k;
		k = kh_put(str, h, mi->seq[i].name, &absent);
		if (absent) kh_val(h, k) = i;
		else has_dup = 1;
	}
	mi->h = h;
	if (has_dup && mm_verbose >= 2)
		fprintf(stderr, "[WARNING] some database sequences have identical sequence names\n");
	return has_dup;
}

int mm_idx_name2id(const mm_idx_t *mi, const char *name)
{
	khash_t(str) *h = (khash_t(str)*)mi->h;
	khint_t k;
	if (h == 0) return -2;
	k = kh_get(str, h, name);
	return k == kh_end(h)? -1 : kh_val(h, k);
}

int mm_idx_getseq(const mm_idx_t *mi, uint32_t rid, uint32_t st, uint32_t en, uint8_t *seq)
{
	uint64_t i, st1, en1;
	if (rid >= mi->n_seq || st >= mi->seq[rid].len) return -1;
	if (en > mi->seq[rid].len) en = mi->seq[rid].len;
	st1 = mi->seq[rid].offset + st;
	en1 = mi->seq[rid].offset + en;
	for (i = st1; i < en1; ++i)
		seq[i - st1] = mm_seq4_get(mi->S, i);
	return en - st;
}

int32_t mm_idx_cal_max_occ(const mm_idx_t *mi, float f)
{
	int i;
	size_t n = 0;
	uint32_t thres;
	khint_t *a, k;
	if (f <= 0.) return INT32_MAX;
	for (i = 0; i < 1<<mi->b; ++i)
		if (mi->B[i].h) n += kh_size((idxhash_t*)mi->B[i].h);
	a = (uint32_t*)malloc(n * 4);
	for (i = n = 0; i < 1<<mi->b; ++i) {
		idxhash_t *h = (idxhash_t*)mi->B[i].h;
		if (h == 0) continue;
		for (k = 0; k < kh_end(h); ++k) {
			if (!kh_exist(h, k)) continue;
			a[n++] = kh_key(h, k)&1? 1 : (uint32_t)kh_val(h, k);
		}
	}
	thres = ks_ksmall_uint32_t(n, a, (uint32_t)((1. - f) * n)) + 1;
	free(a);
	return thres;
}

/*********************************
 * Sort and generate hash tables *
 *********************************/

static void worker_post(void *g, long i, int tid)
{
	int n, n_keys;
	size_t j, start_a, start_p;
	idxhash_t *h;
	mm_idx_t *mi = (mm_idx_t*)g;
	mm_idx_bucket_t *b = &mi->B[i];
	if (b->a.n == 0) return;

	// sort by minimizer
	radix_sort_128x(b->a.a, b->a.a + b->a.n);

	// count and preallocate
	for (j = 1, n = 1, n_keys = 0, b->n = 0; j <= b->a.n; ++j) {
		if (j == b->a.n || b->a.a[j].x>>8 != b->a.a[j-1].x>>8) {
			++n_keys;
			if (n > 1) b->n += n;
			n = 1;
		} else ++n;
	}
	h = kh_init(idx);
	kh_resize(idx, h, n_keys);
	b->p = (uint64_t*)calloc(b->n, 8);

	// create the hash table
	for (j = 1, n = 1, start_a = start_p = 0; j <= b->a.n; ++j) {
		if (j == b->a.n || b->a.a[j].x>>8 != b->a.a[j-1].x>>8) {
			khint_t itr;
			int absent;
			mm128_t *p = &b->a.a[j-1];
			itr = kh_put(idx, h, p->x>>8>>mi->b<<1, &absent);
			assert(absent && j == start_a + n);
			if (n == 1) {
				kh_key(h, itr) |= 1;
				kh_val(h, itr) = p->y;
			} else {
				int k;
				for (k = 0; k < n; ++k)
					b->p[start_p + k] = b->a.a[start_a + k].y;
				radix_sort_64(&b->p[start_p], &b->p[start_p + n]); // sort by position; needed as in-place radix_sort_128x() is not stable
				kh_val(h, itr) = (uint64_t)start_p<<32 | n;
				start_p += n;
			}
			start_a = j, n = 1;
		} else ++n;
	}
	b->h = h;
	assert(b->n == (int32_t)start_p);

	// deallocate and clear b->a
	kfree(0, b->a.a);
	b->a.n = b->a.m = 0, b->a.a = 0;
}
 
static void mm_idx_post(mm_idx_t *mi, int n_threads)
{
	kt_for(n_threads, worker_post, mi, 1<<mi->b);
}

/******************
 * Generate index *
 ******************/

#include <string.h>
#include <zlib.h>
#include "bseq.h"

typedef struct {
	int mini_batch_size;
	uint64_t batch_size, sum_len;
	mm_bseq_file_t *fp;
	mm_idx_t *mi;
} pipeline_t;

typedef struct {
    int n_seq;
	mm_bseq1_t *seq;
	mm128_v a;
} step_t;

static void mm_idx_add(mm_idx_t *mi, int n, const mm128_t *a)
{
	int i, mask = (1<<mi->b) - 1;
	for (i = 0; i < n; ++i) {
		mm128_v *p = &mi->B[a[i].x>>8&mask].a;
		kv_push(mm128_t, 0, *p, a[i]);
	}
}

static void *worker_pipeline(void *shared, int step, void *in)
{
	int i;
    pipeline_t *p = (pipeline_t*)shared;
    if (step == 0) { // step 0: read sequences
        step_t *s;
		if (p->sum_len > p->batch_size) return 0;
        s = (step_t*)calloc(1, sizeof(step_t));
		s->seq = mm_bseq_read(p->fp, p->mini_batch_size, 0, &s->n_seq); // read a mini-batch
		if (s->seq) {
			uint32_t old_m, m;
			assert((uint64_t)p->mi->n_seq + s->n_seq <= UINT32_MAX); // to prevent integer overflow
			// make room for p->mi->seq
			old_m = p->mi->n_seq, m = p->mi->n_seq + s->n_seq;
			kroundup32(m); kroundup32(old_m);
			if (old_m != m)
				p->mi->seq = (mm_idx_seq_t*)krealloc(p->mi->km, p->mi->seq, m * sizeof(mm_idx_seq_t));
			// make room for p->mi->S
			if (!(p->mi->flag & MM_I_NO_SEQ)) {
				uint64_t sum_len, old_max_len, max_len;
				for (i = 0, sum_len = 0; i < s->n_seq; ++i) sum_len += s->seq[i].l_seq;
				old_max_len = (p->sum_len + 7) / 8;
				max_len = (p->sum_len + sum_len + 7) / 8;
				kroundup64(old_max_len); kroundup64(max_len);
				if (old_max_len != max_len) {
					p->mi->S = (uint32_t*)realloc(p->mi->S, max_len * 4);
					memset(&p->mi->S[old_max_len], 0, 4 * (max_len - old_max_len));
				}
			}
			// populate p->mi->seq
			for (i = 0; i < s->n_seq; ++i) {
				mm_idx_seq_t *seq = &p->mi->seq[p->mi->n_seq];
				uint32_t j;
				if (!(p->mi->flag & MM_I_NO_NAME)) {
					seq->name = (char*)kmalloc(p->mi->km, strlen(s->seq[i].name) + 1);
					strcpy(seq->name, s->seq[i].name);
				} else seq->name = 0;
				seq->len = s->seq[i].l_seq;
				seq->offset = p->sum_len;
				// copy the sequence
				if (!(p->mi->flag & MM_I_NO_SEQ)) {
					for (j = 0; j < seq->len; ++j) { // TODO: this is not the fastest way, but let's first see if speed matters here
						uint64_t o = p->sum_len + j;
						int c = seq_nt4_table[(uint8_t)s->seq[i].seq[j]];
						mm_seq4_set(p->mi->S, o, c);
					}
				}
				// update p->sum_len and p->mi->n_seq
				p->sum_len += seq->len;
				s->seq[i].rid = p->mi->n_seq++;
			}
			return s;
		} else free(s);
    } else if (step == 1) { // step 1: compute sketch
        step_t *s = (step_t*)in;
		for (i = 0; i < s->n_seq; ++i) {
			mm_bseq1_t *t = &s->seq[i];
			if (t->l_seq > 0)
				mm_sketch(0, t->seq, t->l_seq, p->mi->w, p->mi->k, t->rid, p->mi->flag&MM_I_HPC, &s->a, p->mi);
			else if (mm_verbose >= 2)
				fprintf(stderr, "[WARNING] the length database sequence '%s' is 0\n", t->name);
			free(t->seq); free(t->name);
		}
		free(s->seq); s->seq = 0;
		return s;
    } else if (step == 2) { // dispatch sketch to buckets
        step_t *s = (step_t*)in;
		mm_idx_add(p->mi, s->a.n, s->a.a);
		kfree(0, s->a.a); free(s);
	}
    return 0;
}

uint64_t encodeKmer(const std::string &str)
{
	uint64_t kmer[2] = {0,0};
	int k = str.length();
	uint64_t shift1 = 2 * (k - 1);

	for (int i = 0; i < k; ++i) 
	{
		int c = seq_nt4_table[(uint8_t)str[i]];
		kmer[0] = kmer[0] << 2 | c;  
		kmer[1] = (kmer[1] >> 2) | (3ULL^c) << shift1;
	}

	return kmer[0] < kmer[1]? kmer[0] : kmer[1];
}

// the parameters of the bloom filter depend only on the number of k-mers
static bloom_parameters down_filter_parameters(uint64_t cnt)
{
	bloom_parameters parameters;
	parameters.projected_element_count = std::max(cnt, (uint64_t)1000);
	parameters.false_positive_probability = 0.001; 
	parameters.maximum_number_of_hashes = 2;

	if (!parameters)
	{
		std::cout << "Error - Invalid set of bloom filter parameters!" << std::endl;
		exit(1);
	}

	parameters.compute_optimal_parameters();
	return parameters;
}

// read the list of k-mers to down-weight (-W) into a bloom filter
static down_filter_t *read_down_kmers(const char *kmer_freq_filename, int k)
{
	std::ifstream idt (kmer_freq_filename);

	fprintf(stderr, "[M::%s::%.3f*%.2f] reading downweighted kmers\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0));

	std::string kmer;
	uint64_t cnt = 0;
	uint64_t freq;
	while(idt >> kmer >> freq)
		cnt++;

	//kmer length used for kmer counting and mapping must be consistent
	if(cnt > 0)
	{
		if(kmer.length() != k)
		{
			fprintf(stderr, "ERROR: input list of k-mers and winnowmap parameter k are inconsistent\n");
			abort();
		}
	}

	//set up bloom filter
	bloom_parameters parameters = down_filter_parameters(cnt);
	down_filter_t *downFilter = new down_filter_t(parameters);

	//read the file again
	idt.clear();
	idt.seekg(0);
	while(idt >> kmer >> freq)
	{
		downFilter->insert(encodeKmer(kmer));
	}

	assert(cnt == downFilter->element_count());

	fprintf(stderr, "[M::%s::%.3f*%.2f] collected downweighted kmers, no. of kmers read=%" PRIu64"\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), cnt);
	fprintf(stderr, "[M::%s::%.3f*%.2f] saved the kmers in a bloom filter: hash functions=%u and size=%llu \n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), parameters.optimal_parameters.number_of_hashes, parameters.optimal_parameters.table_size);
	return downFilter;
}

mm_idx_t *mm_idx_gen(mm_bseq_file_t *fp, int w, int k, int b, int flag, int mini_batch_size, int n_threads, uint64_t batch_size, const char *kmer_freq_filename)
{
	pipeline_t pl;
	if (fp == 0 || mm_bseq_eof(fp)) return 0;
	memset(&pl, 0, sizeof(pipeline_t));
	pl.mini_batch_size = (uint64_t)mini_batch_size < batch_size? mini_batch_size : batch_size;
	pl.batch_size = batch_size;
	pl.fp = fp;
	pl.mi = mm_idx_init(w, k, b, flag);
	pl.mi->downFilter = read_down_kmers(kmer_freq_filename, k);

	kt_pipeline(n_threads < 3? n_threads : 3, worker_pipeline, &pl, 3);
	if (mm_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] collected minimizers\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0));

	mm_idx_post(pl.mi, n_threads);
	if (mm_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] sorted minimizers\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0));

	return pl.mi;
}

mm_idx_t *mm_idx_build(const char *fn, int w, int k, int flag, int n_threads) // a simpler interface; deprecated
{
	mm_bseq_file_t *fp;
	mm_idx_t *mi;
	fp = mm_bseq_open(fn);
	if (fp == 0) return 0;
	mi = mm_idx_gen(fp, w, k, 14, flag, 1<<18, n_threads, UINT64_MAX, NULL);
	mm_bseq_close(fp);
	return mi;
}

mm_idx_t *mm_idx_str(int w, int k, int is_hpc, int bucket_bits, int n, const char **seq, const char **name)
{
	uint64_t sum_len = 0;
	mm128_v a = {0,0,0};
	mm_idx_t *mi;
	khash_t(str) *h;
	int i, flag = 0;

	if (n <= 0) return 0;
	for (i = 0; i < n; ++i) // get the total length
		sum_len += strlen(seq[i]);
	if (is_hpc) flag |= MM_I_HPC;
	if (name == 0) flag |= MM_I_NO_NAME;
	if (bucket_bits < 0) bucket_bits = 14;
	mi = mm_idx_init(w, k, bucket_bits, flag);
	mi->n_seq = n;
	mi->seq = (mm_idx_seq_t*)kcalloc(mi->km, n, sizeof(mm_idx_seq_t)); // ->seq is allocated from km
	mi->S = (uint32_t*)calloc((sum_len + 7) / 8, 4);
	mi->h = h = kh_init(str);
	for (i = 0, sum_len = 0; i < n; ++i) {
		const char *s = seq[i];
		mm_idx_seq_t *p = &mi->seq[i];
		uint32_t j;
		if (name && name[i]) {
			int absent;
			p->name = (char*)kmalloc(mi->km, strlen(name[i]) + 1);
			strcpy(p->name, name[i]);
			kh_put(str, h, p->name, &absent);
			assert(absent);
		}
		p->offset = sum_len;
		p->len = strlen(s);
		for (j = 0; j < p->len; ++j) {
			int c = seq_nt4_table[(uint8_t)s[j]];
			uint64_t o = sum_len + j;
			mm_seq4_set(mi->S, o, c);
		}
		sum_len += p->len;
		if (p->len > 0) {
			a.n = 0;
			mm_sketch(0, s, p->len, w, k, i, is_hpc, &a, mi);
			mm_idx_add(mi, a.n, a.a);
		}
	}
	free(a.a);
	mm_idx_post(mi, 1);
	return mi;
}

/*************
 * index I/O *
 *************/

/*
 * Layout of a saved index (all integers in the byte order of the machine that wrote it):
 *
 *   idx_file_hdr_t
 *   for each part:
 *     idx_part_hdr_t
 *     bit table of the bloom filter with the down-weighted k-mers (-W)
 *     for each sequence: uint32_t name length, uint32_t sequence length, name (no '\0')
 *     for each bucket:   uint32_t length of p[], uint32_t number of keys
 *     for each bucket:   p[], then (key, value) of the hash table
 *     4-bit packed sequences (absent with MM_I_NO_SEQ)
 *
 * The number of parts in the file header stays 0 until all the parts are on disk, so that
 * an interrupted run can't leave an index that looks complete. minimap2 and winnowmap up to
 * 2.03 use another magic: their files don't have the bloom filter, without which the
 * minimizers of the queries can't be selected in the same way as those of the target.
 */
#define IDX_VERSION 1
#define IDX_ENDIAN  0x01020304U
#define IDX_CHUNK   (1ULL<<26) // the packed sequences are read and written in chunks of this size

typedef struct {
	char magic[4];
	uint32_t endian, version, n_parts;
	uint64_t file_size;
} idx_file_hdr_t;

typedef struct {
	int32_t b, w, k, flag;
	uint32_t part, n_seq;
	uint64_t part_size;    // including this header
	uint64_t batch_size;   // -I at the time of indexing
	uint64_t sum_len;      // sum of sequence lengths
	uint64_t name_size;    // size of the block with names and lengths
	uint64_t n_down;       // number of k-mers in the -W list
	uint64_t filter_bits;  // parameters of the bloom filter, to check that this program sets it up in the same way
	uint64_t filter_seed;
	uint64_t filter_hash;
} idx_part_hdr_t;

typedef struct {
	int fd;
	const char *fn;
	mm_idx_t *mi;
	uint32_t (*cnt)[2];    // for each bucket, the length of p[] and the number of keys
	uint64_t *off;         // for each bucket, the position in the file
	uint64_t S_off, S_size;
	std::vector<uint64_t> *buf; // for each thread
} idx_io_t;

static void idx_fatal(const char *fn, const char *fmt, ...)
{
	va_list ap;
	fprintf(stderr, "[ERROR]\033[1;31m index '%s': ", fn);
	va_start(ap, fmt);
	vfprintf(stderr, fmt, ap);
	va_end(ap);
	fprintf(stderr, "\033[0m\n");
	exit(EXIT_FAILURE);
}

static void idx_pread(int fd, const char *fn, void *buf, uint64_t size, uint64_t off)
{
	char *p = (char*)buf;
	while (size > 0) {
		ssize_t r = pread(fd, p, size < 1ULL<<30? size : 1ULL<<30, off);
		if (r < 0 && errno == EINTR) continue;
		if (r < 0) idx_fatal(fn, "failed to read: %s", strerror(errno));
		if (r == 0) idx_fatal(fn, "unexpected end of file");
		p += r, off += r, size -= r;
	}
}

static void idx_pwrite(int fd, const char *fn, const void *buf, uint64_t size, uint64_t off)
{
	const char *p = (const char*)buf;
	while (size > 0) {
		ssize_t r = pwrite(fd, p, size < 1ULL<<30? size : 1ULL<<30, off);
		if (r < 0 && errno == EINTR) continue;
		if (r <= 0) idx_fatal(fn, "failed to write: %s", r < 0? strerror(errno) : "no space left");
		p += r, off += r, size -= r;
	}
}

static uint64_t idx_bucket_off(idx_io_t *io, uint64_t off) // compute io->off[]; return the end of the last bucket
{
	int i;
	for (i = 0; i < 1<<io->mi->b; ++i) {
		io->off[i] = off;
		off += io->cnt[i][0] * 8ULL + io->cnt[i][1] * 16ULL;
	}
	return off;
}

static void idx_io_init(idx_io_t *io, int fd, const char *fn, mm_idx_t *mi, int n_threads)
{
	io->fd = fd, io->fn = fn, io->mi = mi;
	io->cnt = (uint32_t(*)[2])calloc(1ULL<<mi->b, 8);
	io->off = (uint64_t*)calloc(1ULL<<mi->b, 8);
	io->buf = new std::vector<uint64_t>[n_threads > 1? n_threads : 1];
}

static void idx_io_destroy(idx_io_t *io)
{
	free(io->cnt); free(io->off);
	delete[] io->buf;
}

static void worker_dump_bucket(void *g, long i, int tid)
{
	idx_io_t *io = (idx_io_t*)g;
	mm_idx_bucket_t *b = &io->mi->B[i];
	idxhash_t *h = (idxhash_t*)b->h;
	std::vector<uint64_t> &buf = io->buf[tid];
	uint64_t n = 0;
	khint_t k;
	if (h == 0) return;
	buf.resize((uint64_t)b->n + kh_size(h) * 2ULL);
	if (b->n) memcpy(buf.data(), b->p, b->n * 8ULL);
	for (k = 0, n = b->n; k < kh_end(h); ++k)
		if (kh_exist(h, k))
			buf[n++] = kh_key(h, k), buf[n++] = kh_val(h, k);
	idx_pwrite(io->fd, io->fn, buf.data(), n * 8, io->off[i]);
}

static void worker_load_bucket(void *g, long i, int tid)
{
	idx_io_t *io = (idx_io_t*)g;
	mm_idx_bucket_t *b = &io->mi->B[i];
	idxhash_t *h;
	std::vector<uint64_t> &buf = io->buf[tid];
	uint64_t j, n = io->cnt[i][0], n_keys = io->cnt[i][1];
	if (n_keys == 0) return;
	b->n = n;
	b->p = (uint64_t*)malloc(n * 8);
	idx_pread(io->fd, io->fn, b->p, n * 8, io->off[i]);
	buf.resize(n_keys * 2);
	idx_pread(io->fd, io->fn, buf.data(), n_keys * 16, io->off[i] + n * 8);
	b->h = h = kh_init(idx);
	kh_resize(idx, h, n_keys);
	for (j = 0; j < n_keys; ++j) {
		int absent;
		khint_t k = kh_put(idx, h, buf[j<<1], &absent);
		if (!absent) idx_fatal(io->fn, "the file is corrupted");
		kh_key(h, k) = buf[j<<1]; // kh_put() ignores the lowest bit, which marks singletons
		kh_val(h, k) = buf[j<<1|1];
	}
}

static void worker_seq(idx_io_t *io, long i, int is_write)
{
	uint64_t st = i * IDX_CHUNK, len = io->S_size - st < IDX_CHUNK? io->S_size - st : IDX_CHUNK;
	char *p = (char*)io->mi->S + st;
	if (is_write) idx_pwrite(io->fd, io->fn, p, len, io->S_off + st);
	else idx_pread(io->fd, io->fn, p, len, io->S_off + st);
}

static void worker_dump_seq(void *g, long i, int tid) { worker_seq((idx_io_t*)g, i, 1); }
static void worker_load_seq(void *g, long i, int tid) { worker_seq((idx_io_t*)g, i, 0); }

// write one part of an index at _off_; return the end of the part
static uint64_t mm_idx_dump(int fd, const char *fn, uint64_t off, const mm_idx_t *mi, uint32_t part, uint64_t batch_size, int n_threads)
{
	idx_part_hdr_t hdr;
	idx_io_t io;
	down_filter_t *f = (down_filter_t*)mi->downFilter;
	std::vector<char> names;
	uint64_t o, st = off;
	uint32_t i;

	memset(&hdr, 0, sizeof(hdr));
	hdr.b = mi->b, hdr.w = mi->w, hdr.k = mi->k, hdr.flag = mi->flag;
	hdr.part = part, hdr.n_seq = mi->n_seq, hdr.batch_size = batch_size;
	hdr.n_down = f->element_count(), hdr.filter_bits = f->n_bits(), hdr.filter_seed = f->seed(), hdr.filter_hash = f->n_hash();
	for (i = 0; i < mi->n_seq; ++i) {
		uint32_t x[2];
		x[0] = mi->seq[i].name? strlen(mi->seq[i].name) : 0, x[1] = mi->seq[i].len;
		names.insert(names.end(), (char*)x, (char*)x + 8);
		if (x[0]) names.insert(names.end(), mi->seq[i].name, mi->seq[i].name + x[0]);
		hdr.sum_len += mi->seq[i].len;
	}
	hdr.name_size = names.size();

	idx_io_init(&io, fd, fn, (mm_idx_t*)mi, n_threads);
	for (i = 0; i < 1U<<mi->b; ++i)
		if (mi->B[i].h)
			io.cnt[i][0] = mi->B[i].n, io.cnt[i][1] = kh_size((idxhash_t*)mi->B[i].h);
	off += sizeof(hdr);
	idx_pwrite(fd, fn, f->bits(), f->n_bytes(), off);
	off += f->n_bytes();
	idx_pwrite(fd, fn, names.data(), names.size(), off);
	off += names.size();
	idx_pwrite(fd, fn, io.cnt, 8ULL<<mi->b, off);
	off += 8ULL<<mi->b;
	o = idx_bucket_off(&io, off);
	kt_for(n_threads, worker_dump_bucket, &io, 1<<mi->b);
	if (!(mi->flag & MM_I_NO_SEQ)) {
		io.S_off = o, io.S_size = (hdr.sum_len + 7) / 8 * 4;
		kt_for(n_threads, worker_dump_seq, &io, (io.S_size + IDX_CHUNK - 1) / IDX_CHUNK);
		o += io.S_size;
	}
	hdr.part_size = o - st;
	idx_pwrite(fd, fn, &hdr, sizeof(hdr), st);
	idx_io_destroy(&io);
	return o;
}

// read the part of an index at _off_ and move _off_ to the end of the part
static mm_idx_t *mm_idx_load(int fd, const char *fn, uint64_t *off_, uint64_t file_size, uint32_t n_parts, const mm_idxopt_t *opt, int n_threads, const char *kmer_freq_filename)
{
	idx_part_hdr_t hdr;
	mm_idxopt_t def;
	idx_io_t io;
	down_filter_t *f;
	std::vector<char> names;
	mm_idx_t *mi;
	uint64_t o, off = *off_, st = off, sum_len = 0;
	uint32_t i;

	idx_pread(fd, fn, &hdr, sizeof(hdr), off);
	if (hdr.part_size > file_size - off || hdr.b < 0 || hdr.b > 30 || hdr.name_size > hdr.part_size)
		idx_fatal(fn, "the file is corrupted");
	// other settings would select other minimizers from the queries, or silently replace what the user asked for
	if (hdr.k != opt->k || hdr.w != opt->w || (hdr.flag&MM_I_HPC) != (opt->flag&MM_I_HPC))
		idx_fatal(fn, "built with -k %d -w %d%s, but this run uses -k %d -w %d%s. Please use the same preset (-x) and the same -k, -w and -H, or build another index",
				hdr.k, hdr.w, hdr.flag&MM_I_HPC? " -H" : "", opt->k, opt->w, opt->flag&MM_I_HPC? " -H" : "");
	mm_idxopt_init(&def);
	if (opt->batch_size != def.batch_size && opt->batch_size != hdr.batch_size && (n_parts > 1 || hdr.sum_len > opt->batch_size))
		idx_fatal(fn, "built in %u part%s with -I %" PRIu64 ", but this run uses -I %" PRIu64 ". Please leave out -I, or build another index", n_parts, n_parts > 1? "s" : "", hdr.batch_size, opt->batch_size);
	off += sizeof(hdr);

	// down-weighted k-mers
	f = new down_filter_t(down_filter_parameters(hdr.n_down));
	if (f->n_bits() != hdr.filter_bits || f->seed() != hdr.filter_seed || f->n_hash() != hdr.filter_hash)
		idx_fatal(fn, "the bloom filter was set up in a different way. Please build the index again with this version");
	idx_pread(fd, fn, f->bits(), f->n_bytes(), off);
	f->set_count(hdr.n_down);
	off += f->n_bytes();
	if (kmer_freq_filename) { // the list is not needed, but if there is one it must be the same
		down_filter_t *g = read_down_kmers(kmer_freq_filename, hdr.k);
		if (*(bloom_filter*)f != *(bloom_filter*)g)
			idx_fatal(fn, "built with another list of k-mers (%" PRIu64 " k-mers) than '%s' (%" PRIu64 " k-mers). Please use the same list, leave out -W, or build another index",
					hdr.n_down, kmer_freq_filename, (uint64_t)g->element_count());
		delete g;
	} else if (mm_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] using the %" PRIu64 " downweighted kmers saved in the index\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), hdr.n_down);

	// names and lengths
	mi = mm_idx_init(hdr.w, hdr.k, hdr.b, hdr.flag);
	mi->downFilter = f;
	mi->n_seq = hdr.n_seq;
	mi->seq = (mm_idx_seq_t*)kcalloc(mi->km, mi->n_seq, sizeof(mm_idx_seq_t));
	names.resize(hdr.name_size);
	idx_pread(fd, fn, names.data(), names.size(), off);
	for (i = 0, o = 0; i < mi->n_seq; ++i) {
		mm_idx_seq_t *s = &mi->seq[i];
		uint32_t x[2];
		if (o + 8 > names.size()) idx_fatal(fn, "the file is corrupted");
		memcpy(x, &names[o], 8);
		o += 8;
		if (o + x[0] > names.size()) idx_fatal(fn, "the file is corrupted");
		if (!(mi->flag & MM_I_NO_NAME)) {
			s->name = (char*)kmalloc(mi->km, (size_t)x[0] + 1);
			memcpy(s->name, names.data() + o, x[0]);
			s->name[x[0]] = 0;
		}
		o += x[0];
		s->len = x[1], s->offset = sum_len;
		sum_len += s->len;
	}
	if (o != names.size() || sum_len != hdr.sum_len) idx_fatal(fn, "the file is corrupted");
	off += names.size();

	// hash tables
	idx_io_init(&io, fd, fn, mi, n_threads);
	idx_pread(fd, fn, io.cnt, 8ULL<<mi->b, off);
	off += 8ULL<<mi->b;
	o = idx_bucket_off(&io, off);
	io.S_off = o, io.S_size = mi->flag & MM_I_NO_SEQ? 0 : (sum_len + 7) / 8 * 4;
	if (o + io.S_size != st + hdr.part_size) idx_fatal(fn, "the file is corrupted");
	kt_for(n_threads, worker_load_bucket, &io, 1<<mi->b);

	// sequences
	if (!(mi->flag & MM_I_NO_SEQ)) {
		mi->S = (uint32_t*)malloc(io.S_size);
		kt_for(n_threads, worker_load_seq, &io, (io.S_size + IDX_CHUNK - 1) / IDX_CHUNK);
	}
	idx_io_destroy(&io);
	*off_ = st + hdr.part_size;
	return mi;
}

int64_t mm_idx_is_idx(const char *fn)
{
	int fd, is_idx = 0;
	int64_t ret, off_end;
	char magic[4];

	if (strcmp(fn, "-") == 0) return 0; // read from pipe; not an index
	fd = open(fn, O_RDONLY);
	if (fd < 0) return -1; // error
#ifdef WIN32
	if ((off_end = _lseeki64(fd, 0, SEEK_END)) >= 4) {
		_lseeki64(fd, 0, SEEK_SET);
#else
	if ((off_end = lseek(fd, 0, SEEK_END)) >= 4) {
		lseek(fd, 0, SEEK_SET);
#endif // WIN32
		ret = read(fd, magic, 4);
		if (ret == 4 && memcmp(magic, WM_IDX_MAGIC, 4) == 0)
			is_idx = 1;
		else if (ret == 4 && memcmp(magic, MM_IDX_MAGIC, 3) == 0)
			idx_fatal(fn, "written by minimap2 or by winnowmap 2.03 or older. These files don't contain the list of k-mers (-W) that winnowmap needs. Please build the index again with -d of this version");
	}
	close(fd);
	return is_idx? off_end : 0;
}

mm_idx_reader_t *mm_idx_reader_open(const char *fn, const mm_idxopt_t *opt, const char *fn_out)
{
	int64_t is_idx;
	mm_idx_reader_t *r;
	is_idx = mm_idx_is_idx(fn);
	if (is_idx < 0) return 0; // failed to open the index
	r = (mm_idx_reader_t*)calloc(1, sizeof(mm_idx_reader_t));
	r->is_idx = is_idx;
	r->fn = fn, r->fn_out = fn_out;
	if (opt) r->opt = *opt;
	else mm_idxopt_init(&r->opt);
	if (r->is_idx) {
		idx_file_hdr_t hdr;
		if (fn_out) idx_fatal(fn, "option -d needs the sequences, not an index");
		if ((r->fp.idx = fopen(fn, "rb")) == 0) { free(r); return 0; }
		r->idx_size = is_idx;
		idx_pread(fileno(r->fp.idx), fn, &hdr, sizeof(hdr), 0);
		if (hdr.endian != IDX_ENDIAN) idx_fatal(fn, "written on a machine with another byte order");
		if (hdr.version != IDX_VERSION) idx_fatal(fn, "has format version %u, but this program reads version %d. Please build the index again", hdr.version, IDX_VERSION);
		if (hdr.n_parts == 0) idx_fatal(fn, "incomplete: the run that built it was interrupted or is still running");
		if (hdr.file_size != (uint64_t)is_idx) idx_fatal(fn, "the file has %" PRId64 " bytes instead of %" PRIu64 ". Was it copied completely?", is_idx, hdr.file_size);
		r->idx_off = sizeof(hdr), r->idx_n_parts = hdr.n_parts;
	} else {
		if (fn_out) {
			struct stat a, b;
			if (stat(fn, &a) == 0 && stat(fn_out, &b) == 0 && a.st_dev == b.st_dev && a.st_ino == b.st_ino)
				idx_fatal(fn_out, "option -d would overwrite the input sequences");
		}
		r->fp.seq = mm_bseq_open(fn);
	}
	if (fn_out) {
		idx_file_hdr_t hdr;
		if ((r->fp_out = fopen(fn_out, "wb")) == 0) idx_fatal(fn_out, "failed to open for writing: %s", strerror(errno));
		memset(&hdr, 0, sizeof(hdr));
		memcpy(hdr.magic, WM_IDX_MAGIC, 4);
		hdr.endian = IDX_ENDIAN, hdr.version = IDX_VERSION; // n_parts is set at the end
		idx_pwrite(fileno(r->fp_out), fn_out, &hdr, sizeof(hdr), 0);
		r->out_off = sizeof(hdr);
	}
	return r;
}

void mm_idx_reader_close(mm_idx_reader_t *r)
{
	if (r->fp_out) {
		int fd = fileno(r->fp_out);
		if (!r->is_idx && r->n_parts > 0 && mm_idx_reader_eof(r)) { // all parts have been written
			idx_file_hdr_t hdr;
			memset(&hdr, 0, sizeof(hdr));
			memcpy(hdr.magic, WM_IDX_MAGIC, 4);
			hdr.endian = IDX_ENDIAN, hdr.version = IDX_VERSION;
			hdr.n_parts = r->n_parts, hdr.file_size = r->out_off;
			if (fsync(fd) != 0 && errno != EINVAL) idx_fatal(r->fn_out, "failed to write: %s", strerror(errno));
			idx_pwrite(fd, r->fn_out, &hdr, sizeof(hdr), 0);
		}
		if (fclose(r->fp_out) != 0) idx_fatal(r->fn_out, "failed to write: %s", strerror(errno));
	}
	if (r->is_idx) fclose(r->fp.idx);
	else mm_bseq_close(r->fp.seq);
	free(r);
}

mm_idx_t *mm_idx_reader_read(mm_idx_reader_t *r, int n_threads, const char *kmer_freq_filename)
{
	mm_idx_t *mi;
	if ((r->is_idx || r->fp_out) && kmer_freq_filename && access(kmer_freq_filename, R_OK) != 0) {
		fprintf(stderr, "[ERROR]\033[1;31m failed to open the list of k-mers '%s': %s\033[0m\n", kmer_freq_filename, strerror(errno));
		exit(EXIT_FAILURE);
	}
	if (r->is_idx) {
		if (mm_idx_reader_eof(r)) return 0;
		mi = mm_idx_load(fileno(r->fp.idx), r->fn, &r->idx_off, r->idx_size, r->idx_n_parts, &r->opt, n_threads, kmer_freq_filename);
	} else
		mi = mm_idx_gen(r->fp.seq, r->opt.w, r->opt.k, r->opt.bucket_bits, r->opt.flag, r->opt.mini_batch_size, n_threads, r->opt.batch_size, kmer_freq_filename);
	if (mi) {
		if (r->fp_out) {
			r->out_off = mm_idx_dump(fileno(r->fp_out), r->fn_out, r->out_off, mi, r->n_parts, r->opt.batch_size, n_threads);
			if (mm_verbose >= 3)
				fprintf(stderr, "[M::%s::%.3f*%.2f] wrote part %d of the index to '%s'\n", __func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), r->n_parts + 1, r->fn_out);
		}
		mi->index = r->n_parts++;
	}
	return mi;
}

int mm_idx_reader_eof(const mm_idx_reader_t *r) // TODO: in extremely rare cases, mm_bseq_eof() might not work
{
	return r->is_idx? r->idx_off >= (uint64_t)r->idx_size : mm_bseq_eof(r->fp.seq);
}

#include <ctype.h>
#include <zlib.h>
#include "ksort.h"
#include "kseq.h"
KSTREAM_DECLARE(gzFile, gzread)

#define sort_key_bed(a) ((a).st)
KRADIX_SORT_INIT(bed, mm_idx_intv1_t, sort_key_bed, 4)

mm_idx_intv_t *mm_idx_read_bed(const mm_idx_t *mi, const char *fn, int read_junc)
{
	gzFile fp;
	kstream_t *ks;
	kstring_t str = {0,0,0};
	mm_idx_intv_t *I;

	fp = fn && strcmp(fn, "-")? gzopen(fn, "r") : gzdopen(fileno(stdin), "r");
	if (fp == 0) return 0;
	I = (mm_idx_intv_t*)calloc(mi->n_seq, sizeof(*I));
	ks = ks_init(fp);
	while (ks_getuntil(ks, KS_SEP_LINE, &str, 0) >= 0) {
		mm_idx_intv_t *r;
		mm_idx_intv1_t t = {-1,-1,-1,-1,0};
		char *p, *q, *bl, *bs;
		int32_t i, id = -1, n_blk = 0;
		for (p = q = str.s, i = 0;; ++p) {
			if (*p == 0 || *p == '\t') {
				int32_t c = *p;
				*p = 0;
				if (i == 0) { // chr
					id = mm_idx_name2id(mi, q);
					if (id < 0) break; // unknown name; TODO: throw a warning
				} else if (i == 1) { // start
					t.st = atol(q); // TODO: watch out integer overflow!
					if (t.st < 0) break;
				} else if (i == 2) { // end
					t.en = atol(q);
					if (t.en < 0) break;
				} else if (i == 4) { // BED score
					t.score = atol(q);
				} else if (i == 5) { // strand
					t.strand = *q == '+'? 1 : *q == '-'? -1 : 0;
				} else if (i == 9) {
					if (!isdigit(*q)) break;
					n_blk = atol(q);
				} else if (i == 10) {
					bl = q;
				} else if (i == 11) {
					bs = q;
					break;
				}
				if (c == 0) break;
				++i, q = p + 1;
			}
		}
		if (id < 0 || t.st < 0 || t.st >= t.en) continue;
		r = &I[id];
		if (i >= 11 && read_junc) { // BED12
			int32_t st, sz, en;
			st = strtol(bs, &bs, 10); ++bs;
			sz = strtol(bl, &bl, 10); ++bl;
			en = t.st + st + sz;
			for (i = 1; i < n_blk; ++i) {
				mm_idx_intv1_t s = t;
				if (r->n == r->m) {
					r->m = r->m? r->m + (r->m>>1) : 16;
					r->a = (mm_idx_intv1_t*)realloc(r->a, sizeof(*r->a) * r->m);
				}
				st = strtol(bs, &bs, 10); ++bs;
				sz = strtol(bl, &bl, 10); ++bl;
				s.st = en, s.en = t.st + st;
				en = t.st + st + sz;
				if (s.en > s.st) r->a[r->n++] = s;
			}
		} else {
			if (r->n == r->m) {
				r->m = r->m? r->m + (r->m>>1) : 16;
				r->a = (mm_idx_intv1_t*)realloc(r->a, sizeof(*r->a) * r->m);
			}
			r->a[r->n++] = t;
		}
	}
	free(str.s);
	ks_destroy(ks);
	gzclose(fp);
	return I;
}

int mm_idx_bed_read(mm_idx_t *mi, const char *fn, int read_junc)
{
	int32_t i;
	if (mi->h == 0) mm_idx_index_name(mi);
	mi->I = mm_idx_read_bed(mi, fn, read_junc);
	if (mi->I == 0) return -1;
	for (i = 0; i < mi->n_seq; ++i) // TODO: eliminate redundant intervals
		radix_sort_bed(mi->I[i].a, mi->I[i].a + mi->I[i].n);
	return 0;
}

int mm_idx_bed_junc(const mm_idx_t *mi, int32_t ctg, int32_t st, int32_t en, uint8_t *s)
{
	int32_t i, left, right;
	mm_idx_intv_t *r;
	memset(s, 0, en - st);
	if (mi->I == 0 || ctg < 0 || ctg >= mi->n_seq) return -1;
	r = &mi->I[ctg];
	left = 0, right = r->n;
	while (right > left) {
		int32_t mid = left + ((right - left) >> 1);
		if (r->a[mid].st >= st) right = mid;
		else left = mid + 1;
	}
	for (i = left; i < r->n; ++i) {
		if (st <= r->a[i].st && en >= r->a[i].en && r->a[i].strand != 0) {
			if (r->a[i].strand > 0) {
				s[r->a[i].st - st] |= 1, s[r->a[i].en - 1 - st] |= 2;
			} else {
				s[r->a[i].st - st] |= 8, s[r->a[i].en - 1 - st] |= 4;
			}
		}
	}
	return left;
}
