// Builds an index from sequences, loads a saved one, and compares everything that mapping uses:
// settings, k-mer filter, names, lengths, sequences, and the positions of every minimizer.
// Needs the memory of two indexes.
//
//   make && g++ -std=c++11 -O2 -fopenmp -DHAVE_KALLOC -w -Isrc test/compare_index.c -o bin/compare_index -Lsrc -lwinnowmap -lm -lz -lpthread
//   bin/compare_index <preset> <-I> <threads> <target.fa> <target.wmi> [list of k-mers]
#include "../src/index.c" // for the hidden types

static void check(bool ok, const char *what)
{
	if (ok) return;
	printf("DIFFERENT: %s\n", what);
	exit(1);
}

int main(int argc, char *argv[])
{
	mm_idxopt_t io;
	mm_mapopt_t mo;
	mm_idx_t *a, *b;
	uint64_t n_keys = 0, n_pos = 0, n_bases = 0;
	int part;
	if (argc < 6) { fprintf(stderr, "Usage: compare_index <preset> <-I> <threads> <target.fa> <target.wmi> [list of k-mers]\n"); return 2; }
	const char *kmers = argc > 6? argv[6] : 0;
	int n_threads = atoi(argv[3]);
	mm_realtime0 = realtime();
	mm_set_opt(0, &io, &mo);
	if (mm_set_opt(argv[1], &io, &mo) < 0) return 2;
	io.batch_size = strtoull(argv[2], 0, 10);
	mm_idx_reader_t *ra = mm_idx_reader_open(argv[4], &io, 0), *rb = mm_idx_reader_open(argv[5], &io, 0);
	if (ra == 0 || rb == 0) return 2;
	for (part = 0;; ++part) {
		a = mm_idx_reader_read(ra, n_threads, kmers);
		b = mm_idx_reader_read(rb, n_threads, 0); // with the k-mers in the index
		check(!a == !b, "number of parts");
		if (a == 0) break;
		check(a->b == b->b && a->w == b->w && a->k == b->k && a->flag == b->flag && a->n_seq == b->n_seq && a->index == b->index, "settings");
		check(*a->downFilter == *b->downFilter, "k-mer filter");
		uint64_t sum = 0;
		for (uint32_t i = 0; i < a->n_seq; ++i) {
			const mm_idx_seq_t *s = &a->seq[i], *t = &b->seq[i];
			check(strcmp(s->name, t->name) == 0 && s->len == t->len && s->offset == t->offset, "names or lengths");
			sum += s->len;
		}
		check(memcmp(a->S, b->S, (sum + 7) / 8 * 4) == 0, "sequences");
		n_bases += sum;
		for (uint32_t i = 0; i < 1U<<a->b; ++i) {
			const mm_idx_bucket_t *p = &a->B[i], *q = &b->B[i];
			idxhash_t *g = (idxhash_t*)p->h, *h = (idxhash_t*)q->h;
			check(!g == !h && p->n == q->n, "buckets");
			if (g == 0) continue;
			check(kh_size(g) == kh_size(h), "number of minimizers");
			check(p->n == 0 || memcmp(p->p, q->p, p->n * 8ULL) == 0, "positions of minimizers");
			for (khint_t k = 0; k < kh_end(g); ++k) {
				if (!kh_exist(g, k)) continue;
				khint_t l = kh_get(idx, h, kh_key(g, k));
				check(l != kh_end(h) && kh_key(g, k) == kh_key(h, l) && kh_val(g, k) == kh_val(h, l), "minimizers");
				n_pos += kh_key(g, k)&1? 1 : (uint32_t)kh_val(g, k);
			}
			n_keys += kh_size(g);
		}
		mm_idx_destroy(a);
		mm_idx_destroy(b);
	}
	printf("IDENTICAL: %d part(s), %" PRIu64 " bases, %" PRIu64 " different minimizers at %" PRIu64 " positions\n", part, n_bases, n_keys, n_pos);
	return 0;
}
