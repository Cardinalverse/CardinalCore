#ifndef CARDINAL_CORE_ORDER
#define CARDINAL_CORE_ORDER

#include <bit>
#include <memory>
#include "core.h"

#define SMALL_SORT_THRESHOLD 16

//// Order
//---------
// Traits supporting ordering

// An Ord Vec can be re-ordered and sorted
// - MUST have compare(i, j) -> 0 if o[i] == o[j]
// - MUST have compare(i, j) < 0 if o[i] < o[j]
// - MUST have compare(i, j) > 0 if o[i] < o[j]
// - SHOULD treat incomparables as sorting last and equivalently
template<class O>
concept Ord = Vec<O> &&
	requires(std::remove_cvref_t<O>& o, ptrdiff_t i, ptrdiff_t j)
	{
		{ o.compare(i, j) } -> Num;
		{ o.swap(i, j) };
	};

// An Ord Vec that re-orders indices instead of values
template<Vec V, Ord Index, Num T = double>
struct vec_ordered : vec_indexed<V,Index,T>
{
	T compare(const ptrdiff_t i, const ptrdiff_t j) const noexcept
	{
		if constexpr ( Ord<V> )
		{
			bool lok = is_valid(this->index, i);
			bool rok = is_valid(this->index, j);
			if ( lok && rok )
			{
				auto ii = this->index[i];
				auto jj = this->index[j];
				T cmp = this->data.compare(ii, jj);
				return cmp ? cmp : ii - jj;
			}
			else
				return lok - rok;
		}
		else
		{
			T lhs = (*this)[i];
			T rhs = (*this)[j];
			if ( !is_na(lhs) && !is_na(rhs) )
				return lhs - rhs ? lhs - rhs : this->index[i] - this->index[j];
			else
				return is_na(lhs) - is_na(rhs);
		}
	}

	void swap(const ptrdiff_t i, const ptrdiff_t j) noexcept
	{
		this->index.swap(i, j);
	}
};

// An Ord Vec that compares by keys parallel to the data
template<Ord V, Ord Keys, Num T = double>
struct vec_keyed
{
	V data;
	Keys keys;

	ptrdiff_t ssize() const noexcept { return keys.ssize(); }

	T operator[](ptrdiff_t i) const noexcept
	{
		return data[i];
	}

	T compare(const ptrdiff_t i, const ptrdiff_t j) const noexcept
	{
		T cmp = keys.compare(i, j);
		return cmp ? cmp : data.compare(i, j);
	}

	void swap(const ptrdiff_t i, const ptrdiff_t j) noexcept
	{
		data.swap(i, j);
		keys.swap(i, j);
	}
};

//// Ordering utilities
//-----------------------
// Utilities supporting sorting and selection

// Maximum of 2 numbers
template<Num L, Num R>
L max2(const L x, const R y) noexcept { return x > y ? x : y; }

// Minimum of 2 numbers
template<Num L, Num R>
L min2(const L x, const R y) noexcept { return x < y ? x : y; }

// Clamp x to [lo, hi]
template<Num T, Num L, Num R>
T clamp(const T x, const L lo, const R hi) noexcept
{
	return min2(max2(x, lo), hi);
}

// Recusion depth limit for a balanced binary tree
template<Num T>
size_t max_depth(T n) noexcept
{
	return 1 + std::bit_width(static_cast<size_t>(n));
}

// Is x unsorted?
template<Ord V>
bool is_unsorted(V x) noexcept
{
	for ( ptrdiff_t i = 1; i < x.ssize(); ++i )
	{
		if ( x.compare(i - 1, i) > 0 )
			return true;
	}
	return false;
}

//// Insertion sort
//-----------------
// Sorting small arrays

// Sort an vector x in [b.start, b.stop)
template<Ord V>
void isort(V x, bounds b) noexcept
{
	for ( ptrdiff_t i = b.start + 1; i < b.stop; ++i )
	{
		ptrdiff_t j = i;
		while ( j > b.start && x.compare(j, j - 1) < 0 )
		{
			x.swap(j, j - 1);
			--j;
		}
	}
}

// Sort a vector x
template<Ord V>
void isort(V x) noexcept
{
	isort(x, {0, x.ssize()});
}

//// QuickSort
//------------
// Pivot-based comparison sorting

// Select a pivot and partition range [x[lo], x[hi]]
// - All x[i] left of pivot are <= pivot
// - All x[i] right of pivot are >= pivot
// - Returns the pivot
template<Ord V>
ptrdiff_t partition(V x, const ptrdiff_t lo, const ptrdiff_t hi) noexcept
{
	// invariants
	assert(lo <= hi);
	assert(0 <= lo && lo < x.ssize());
	assert(0 <= hi && hi < x.ssize());
	// Sedgewick's median of 1st/mid/last
	ptrdiff_t mid = (lo + hi) / 2;
	if ( x.compare(mid, lo) < 0 ) x.swap(mid, lo);
	if ( x.compare(hi, lo) < 0 ) x.swap(hi, lo);
	if ( x.compare(hi, mid) < 0 ) x.swap(hi, mid);
	// if n <= 3 then return early
	if ( hi - lo < 3 ) return mid;
	ptrdiff_t p = hi - 1;
	// park pivot
	x.swap(mid, p);
	// prepare pointers
	ptrdiff_t i = lo;
	ptrdiff_t j = p;
	// use Hoare's partition method
	while(true)
	{
		// find next item not less than pivot
		while ( x.compare(++i, p) < 0 ) {};
		// find next item not greater than pivot
		while ( x.compare(--j, p) > 0 ) {};
		// check if pointers crossed
		if ( i >= j ) break;
		// swap pointers
		x.swap(i, j);
	}
	// swap pivot to final position
	x.swap(i, p);
	// return index
	return i;
}

// Sort an vector x in [b.start, b.stop)
template<Ord V>
void qsort(V x, const bounds b)
{
	// invariants
	assert(b.start <= b.stop);
	assert(0 <= b.start && b.start <= x.ssize());
	assert(0 <= b.stop && b.stop <= x.ssize());
	// check for small array
	if ( b.stop - b.start <= SMALL_SORT_THRESHOLD )
	{
		isort(x, b);
		return;
	}
	// initialize stack
	ptrdiff_t top = -1;
	struct frame { ptrdiff_t lo, hi; };
	auto stack = std::make_unique<frame[]>(max_depth(b.stop - b.start));
	stack[++top] = {b.start, b.stop - 1};
	// recursively partition the array
	while ( top >= 0 )
	{
		// pop and partition current subarray
		frame cur = stack[top--];
		// check for small subarray
		if ( cur.hi - cur.lo < SMALL_SORT_THRESHOLD )
		{
			isort(x, {cur.lo, cur.hi + 1});
			continue;
		}
		ptrdiff_t p = partition(x, cur.lo, cur.hi);
		// push larger subarray then smaller subarray
		if ( p - cur.lo < cur.hi - p )
		{
			// left < right => push right, then left
			if ( p + 1 < cur.hi )
				stack[++top] = {p + 1, cur.hi};
			if ( p - 1 > cur.lo )
				stack[++top] = {cur.lo, p - 1};
		}
		else
		{
			// left > right => push left, then right
			if ( p - 1 > cur.lo )
				stack[++top] = {cur.lo, p - 1};
			if ( p + 1 < cur.hi )
				stack[++top] = {p + 1, cur.hi};
		}
	}
}

// Sort a vector x
template<Ord V>
void qsort(V x)
{ 
	qsort(x, {0, x.ssize()});
}

// Sort indices of a vector x
template<Ord Index, Vec V>
void qsort_index(Index index, const V x, const bounds b)
{
	qsort(vec_ordered<V,Index>{x, index}, b);
}

template<Ord Index, Vec V>
void qsort_index(Index index, const V x)
{
	qsort_index(index, x, {0, index.ssize()});
}

// Sort vector x by keys
template<Ord Keys, Ord V>
void qsort_by_key(Keys keys, V x, const bounds b)
{
	qsort(vec_keyed<V,Keys>{x, keys}, b);
}

template<Ord Keys, Ord V>
void qsort_by_key(Keys keys, V x)
{
	qsort_by_key(keys, x, {0, keys.ssize()});
}

//// QuickSelect
//--------------
// Pivot-based comparison selection

// Select k-th ranked element in vector x in [b.start, b.stop)
template<Ord V, Num Rank>
auto qselect(V x, const Rank k, const bounds b) noexcept
{
	// invariants
	assert(b.start <= b.stop);
	assert(0 <= b.start && b.start <= x.ssize());
	assert(0 <= b.stop && b.stop <= x.ssize());
	assert(0 <= k && k < x.ssize());
	// recursively partition the array
	ptrdiff_t lo = b.start;
	ptrdiff_t hi = b.stop - 1;
	do {
		if ( lo == hi )
			return x[lo];
		ptrdiff_t p = partition(x, lo, hi);
		// return k-th element or partition again
		if ( k == p )
			return x[k];
		else if ( k < p )
			hi = p - 1;
		else
			lo = p + 1;
	}
	while (true);
}

// Select k-th ranked element in vector x
template<Ord V, Num Rank>
auto qselect(V x, const Rank k) noexcept
{
	return qselect(x, k, {0, x.ssize()});
}

// Select k-th ranked index of vector x in [index[b.start], index[b.stop])
template<Ord Index, Vec V, Num Rank>
auto qselect_index(Index index, const V x, const Rank k, const bounds b) noexcept
{
	return qselect(vec_ordered<V,Index>{x, index}, k, b);
}

// Select k-th ranked index of vector x
template<Ord Index, Vec V, Num Rank>
auto qselect_index(Index index, const V x, const Rank k) noexcept
{
	return qselect(vec_ordered<V,Index>{x, index}, k, {0, index.ssize()});
}

//// Median and MAD
//-----------------

// Computes median of array x
// - NA/missing/incomparable values are ignored
template<Vec V>
double qmedian(const V x)
{
	if ( x.ssize() == 0 )
		return na_value<double>();
	// initialize index
	local_vec<typeof_vec<V>> xout{x.ssize()};
	xout.assign(x);
	// find count of non-NA items
	ptrdiff_t n = nobs(mask(x));
	// compute median
	ptrdiff_t k = n / 2;
	if ( n % 2 == 0 )
	{
		double m1 = qselect(xout.borrow(), k - 1);
		double m2 = qselect(xout.borrow(), k);
		return 0.5 * (m1 + m2);
	}
	else
	{
		return qselect(xout.borrow(), k);
	}
}

// Computes MAD (Median Absolute Deviation) of array x
// - Default constant is chosen so SD ~= MAD for if x ~ Normal
template<Vec V>
double qmad(const V x, double center, double constant = 1.4826)
{
	if ( x.ssize() == 0 )
		return na_value<double>();
	return constant * qmedian(abs(x - center));
}

//// Bucketing
//-------------

enum Ends {
	RightOpen,
	LeftOpen,
};

// Find interval in breaks containing x
// - If Rightopen, find the interval where v[i] <= x < v[i + 1]
// - If LeftOpen, find the interval where v[i] < x <= v[i + 1]
// - Intervals are v[0] = -Inf, v[i] = breaks[i - 1], v[N] = Inf
template<Ends E = RightOpen, Num Index = ptrdiff_t, Num L, Vec R>
Index find_interval(const L x, const R breaks, Index init = 0) noexcept
{
	if ( is_na(x) )
		return na_value<Index>();
	if ( breaks.ssize() <= 0 )
		return 0;
	Index lo = 0;
	Index hi = breaks.ssize() - 1;
	// find valid boundaries
	while ( lo < hi && !is_valid(breaks, lo) ) ++lo;
	while ( lo < hi && !is_valid(breaks, hi) ) --hi;
	// update boundaries based on hint from init
	if ( lo < init && init < hi )
	{
		if ( x > breaks[init] )
		{
			if constexpr ( E == RightOpen ) {
				if ( x < breaks[init + 1] )
					return init + 1;
			}
			else {
				if ( x <= breaks[init + 1] )
					return init + 1;
			}
			lo = init + 1;
		}
		else if ( x < breaks[init] )
		{
			if constexpr ( E == RightOpen ) {
				if ( x > breaks[init - 1] )
					return init;
			}
			else {
				if ( x >= breaks[init - 1] )
					return init;
			}
			hi = init - 1;
		}
		else
			return init + (E == RightOpen);
	}
	// binary search for x
	while ( lo < hi )
	{
		Index mid = (lo + hi) / 2;
		if ( !is_valid(breaks, mid) )
			hi = mid - 1;
		else if ( x > breaks[mid] )
			lo = mid + 1;
		else if ( x < breaks[mid] )
			hi = mid - 1;
		else
			return mid + (E == RightOpen);
	}
	// return interval
	if ( x < breaks[lo] )
		return lo;
	else if ( x > breaks[lo] )
		return lo + 1;
	else
		return lo + (E == RightOpen);
}

// Find interval in breaks containing each x[i] in x
template<Ends E = RightOpen, Num Index = ptrdiff_t, Vec L, Vec R>
void find_interval(vec<Index> index, const L x, const R breaks) noexcept
{
	bool not_sorted = is_unsorted(x);
	for ( ptrdiff_t i = 0; i < x.ssize(); ++i )
	{
		if ( i == 0 || not_sorted )
			index[i] = find_interval<E,Index>(x[i], breaks);
		else
			index[i] = find_interval<E,Index>(x[i], breaks, index[i - 1]);
	}
}

template<Num Index, Num T>
struct find_intervals
{
	vec<Index> index;       // out
	vec<T> x;               // in
	vec<T> breaks;          // in
	bool left_open = false; // in

	ptrdiff_t ssize() const { return index.ssize(); }

	void operator()()
	{
		if ( left_open )
			find_interval<LeftOpen>(index, x, breaks);
		else
			find_interval<RightOpen>(index, x, breaks);
	}

	void operator()(bounds b, task ctx)
	{
		find_intervals{index.slice(b), x.slice(b), breaks, left_open}();
	}
};

template<Num Index, Num T, Dim Buckets = Cols>
struct count_intervals
{
	mat<Index> counts;             // out
	vecs_pack<Index,Index> index; // out
	vecs_pack<T,Index> x;         // in
	vec<T> breaks;                // in
	bool left_open = false;       // in

	ptrdiff_t ssize() const { return index.ssize(); }

	void operator()(bounds b, task ctx)
	{
		local_vec<Index> n{Buckets == Cols ? counts.ncols() : counts.nrows()};
		for ( ptrdiff_t i = b.start; i < b.stop; ++i )
		{
			n.fill(0);
			vec<Index> _index = index.get(i);
			if ( left_open )
				find_interval<LeftOpen>(_index, x.get(i), breaks);
			else
				find_interval<RightOpen>(_index, x.get(i), breaks);
			for ( ptrdiff_t j = 0; j < _index.ssize(); ++j )
				++n[_index[j]];
			if ( Buckets == Cols )
				counts.row(i).assign(n.borrow());
			else
				counts.col(i).assign(n.borrow());
		}
	}
};

template<Num Index, Dim Buckets = Cols>
struct count_buckets
{
	mat<Index> count;              // out
	vecs_pack<Index,Index> bucket; // in

	ptrdiff_t ssize() const { return bucket.ssize(); }

	void operator()()
	{
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			vec<Index> _bucket = bucket.get(i);
			if constexpr ( Buckets == Cols )
			{
				vec<Index> _count = count.row(i);
				for ( ptrdiff_t j = 0; j < _bucket.len; ++j )
					_count[_bucket[j]]++;
			}
			else
			{
				vec<Index> _count = count.col(i);
				for ( ptrdiff_t j = 0; j < _bucket.len; ++j )
					_count[_bucket[j]]++;
			}
		}
	}

	void operator()(bounds b, task ctx)
	{
		if constexpr ( Buckets == Cols )
			count_buckets{count.slice_rows(b), bucket.slice(b)}();
		else
			count_buckets{count.slice_cols(b), bucket.slice(b)}();
	}
};

template<Num Index, Num T, Dim Buckets = Cols>
struct scatter_buckets
{
	mat<Index> offset;             // out
	vec<T> dst;                    // out
	vecs_pack<T,Index> src;        // in
	vecs_pack<Index,Index> bucket; // in

	ptrdiff_t ssize() const { return bucket.ssize(); }

	void operator()()
	{
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			vec<T> _src = src.get(i);
			vec<Index> _bucket = bucket.get(i);
			if constexpr ( Buckets == Cols )
			{
				vec<Index> _offset = offset.row(i);
				for ( ptrdiff_t j = 0; j < _src.len; ++j )
					dst[_offset[_bucket[j]]++] = _src[j];
			}
			else
			{
				vec<Index> _offset = offset.col(i);
				for ( ptrdiff_t j = 0; j < _src.len; ++j )
					dst[_offset[_bucket[j]]++] = _src[j];
			}
		}
	}

	void operator()(bounds b, task ctx)
	{
		if constexpr ( Buckets == Cols )
		{
			scatter_buckets{
				.offset = offset.slice_rows(b),
				.dst = dst,
				.src = src.slice(b),
				.bucket = bucket.slice(b),
			}();
		}
		else
		{
			scatter_buckets{
				.offset = offset.slice_cols(b),
				.dst = dst,
				.src = src.slice(b),
				.bucket = bucket.slice(b),
			}();
		}
	}
};

//// Ordering
//-----------

template<Num T, Num Keys, Num Index>
struct argsorts
{
	vecs_pack<Keys,Index> keys; // out
	vecs_pack<T,Index> x;       // out

	ptrdiff_t ssize() const { return keys.ssize(); }

	void operator()()
	{
		for ( ptrdiff_t i = 0; i < keys.ssize(); ++i )
		{
			qsort_by_key(keys.get(i), x.get(i));
		}
	}

	void operator()(bounds b, task ctx)
	{
		argsorts{keys.slice(b), x.slice(b)}();
	}
};

//// Extrema
//-----------

template<Num Out, Num In, Num Index>
struct argmaxs
{
	vec<Out> xout;            // out
	vecs_pack<In,Index> keys; // in
	vecs_pack<Out,Index> x;   // in

	ptrdiff_t ssize() const { return xout.ssize(); }

	void operator()()
	{
		for ( ptrdiff_t i = 0; i < xout.ssize(); ++i )
		{
			Index arg = argmax(keys.get(i));
			vec<Out> xi = x.get(i);
			if ( is_valid(xi, arg) )
				xout[i] = xi[arg];
		}
	}

	void operator()(bounds b, task ctx)
	{
		argmaxs{xout.slice(b), keys.slice(b), x.slice(b)}();
	}
};

template<Num Out, Num In, Num Index>
struct argmins
{
	vec<Out> xout;            // out
	vecs_pack<In,Index> keys; // in
	vecs_pack<Out,Index> x;   // in

	ptrdiff_t ssize() const { return xout.ssize(); }

	void operator()()
	{
		for ( ptrdiff_t i = 0; i < xout.ssize(); ++i )
		{
			Index arg = argmin(keys.get(i));
			vec<Out> xi = x.get(i);
			if ( is_valid(xi, arg) )
				xout[i] = xi[arg];
		}
	}

	void operator()(bounds b, task ctx)
	{
		argmins{xout.slice(b), keys.slice(b), x.slice(b)}();
	}
};

#endif // CARDINAL_CORE_ORDER
