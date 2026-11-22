#ifndef CARDINAL_CORE_PEAKS
#define CARDINAL_CORE_PEAKS

#include "core.h"
#include "search.h"
#include "signal.h"

//// Peaks vector
//---------------
// Summarize peaks in a signal

enum Noise {
	// Mean absolute deviation around mean lagged differences
	DiffMAD,
	// Standard deviation of smooth signal minus original signal
	SmoothSD,
	// Median absolute deviation of smooth signal minus original signal
	SmoothMAD,
};

// A vector with peaks
// - Signal y sampled at points x
// - Peaks are local maxima among k points
// - MUST have y.ssize() == x.ssize()
template<Vec U, Vec V>
struct peaks
{
	U y;
	V x;
	int k = 5;

	ptrdiff_t ssize() const noexcept { return y.ssize(); }

	auto operator[](ptrdiff_t i) const noexcept
	{
		return is_peak(i) ? y[i] : static_cast<typeof_vec<U>>(0);
	}
	
	// Check if element at i is a peak
	// - A peak is > all k/2 points to left
	// - A peak is >= all k/2 points to right
	bool is_peak(ptrdiff_t i) const noexcept
	{
		int hk = k / 2;
		if ( i < hk || i >= ssize() - hk )
			return false;
		for ( ptrdiff_t j = i - 1; j >= i - hk; --j ) {
			if ( diff(y[j], y[i]) >= 0 )
				return false;
		}
		for ( ptrdiff_t j = i + 1; j <= i + hk; ++j ) {
			if ( diff(y[j], y[i]) > 0 )
				return false;
		}
		return true;
	}

	// Get the count of peaks
	ptrdiff_t count() const noexcept
	{
		ptrdiff_t n = 0;
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
			n += is_peak(i);
		return n;
	}

	// Get the signal-to-noise ratio of a peak
	template<Num T = double>
	T snr(ptrdiff_t i, Noise method, ptrdiff_t wlen = 0) const noexcept
	{
		assert(is_peak(i));
		return coerce_cast<T>(y[i]) / noise<T>(i, method, wlen);
	}

	// Sum of peak at i
	template<Num T = double>
	T sum(ptrdiff_t i) const noexcept
	{
		assert(is_peak(i));
		return sum(left_end(i), right_end(i));
	}

	// Sum of signal on closed interval [lo, hi]
	template<Num T = double>
	T sum(ptrdiff_t lo, ptrdiff_t hi) const noexcept
	{
		T sum = 0;
		for ( ptrdiff_t i = lo; i <= hi; ++i )
			sum += y[i];
		return sum;
	}

	// Area of peak at i
	// - Integrates signal y sampled at x
	// - Computed using trapezoidal rule
	template<Num T = double>
	T area(ptrdiff_t i) const noexcept
	{
		assert(is_peak(i));
		return area(left_end(i), right_end(i));
	}

	// Area of signal on closed interval [lo, hi]
	// - Integrates signal y sampled at x
	// - Computed using trapezoidal rule
	template<Num T = double>
	T area(ptrdiff_t lo, ptrdiff_t hi) const noexcept
	{
		assert(x.ssize() == y.ssize());
		T area = 0;
		auto y_ = coerce<T>(y);
		auto x_ = coerce<T>(x);
		for ( ptrdiff_t i = lo; i < hi; ++i )
		{
			T dx = x_[i + 1] - x_[i];
			area += 0.5 * (y_[i + 1] + y_[i]) * dx;
		}
		return area;
	}

	// Prominence of peak at i (height above lowest contour line)
	// - Lowest contour line is the higher of its bases
	// - Window wlen gives number of points to search
	// - Window is centered on the peak at i
	template<Num T = double>
	T prominence(ptrdiff_t i, double wlen = 0) const noexcept
	{
		assert(is_peak(i));
		ptrdiff_t wl = wlen > 0 ? wlen : ssize();
		return prominence(i, left_base(i, wl), right_base(i, wl));
	}

	// Prominence of peak at i (given bases at lo and hi)
	template<Num T = double>
	T prominence(ptrdiff_t i, ptrdiff_t lo, ptrdiff_t hi) const noexcept
	{
		T ylo = coerce_cast<T>(y[lo]);
		T yhi = coerce_cast<T>(y[hi]);
		T ymax = ylo;
		for ( ptrdiff_t i = lo; i <= hi; ++i )
			ymax = y[i] > ymax ? y[i] : ymax;
		return y[i] - (ylo > yhi ? ylo : yhi);
	}

	// Centroid of peak at i
	template<Num T = double>
	T centroid(ptrdiff_t i) const noexcept
	{
		assert(is_peak(i));
		return centroid(x, left_end(i), right_end(i));
	}

	// Centroid of peak at i
	template<Num T = double>
	T centroid(ptrdiff_t lo, ptrdiff_t hi) const noexcept
	{
		T sxy = 0;
		T sy = 0;
		for ( ptrdiff_t i = lo; i <= hi; ++i )
		{
			sxy += y[i] * x[i];
			sy += y[i];
		}
		return sxy / sy;
	}

	// Width of peak at i (at a fraction of max)
	template<Num T = double>
	T width(ptrdiff_t i, double fmax = 0.5) const noexcept
	{
		assert(is_peak(i));
		return right_ips<T>(i, fmax) - left_ips<T>(i, fmax);
	}

	// Find left endpoint of a peak at i (nearest local minimum)
	ptrdiff_t left_end(ptrdiff_t i) const noexcept
	{
		assert(is_peak(i));
		ptrdiff_t end = clamp(i, 0, ssize() - 1);
		while ( i > 0 && i >= end - (k / 2) )
		{
			if ( diff(y[--i], y[end]) < 0 )
				end = i;
		}
		return end;
	}

	// Find right endpoint of a peak at i (nearest local minimum)
	ptrdiff_t right_end(ptrdiff_t i) const noexcept
	{
		assert(is_peak(i));
		ptrdiff_t end = clamp(i, 0, ssize() - 1);
		while ( i < ssize() - 1 && i <= end + (k / 2) )
		{
			if ( diff(y[++i], y[end]) < 0 )
				end = i;
		}
		return end;
	}

	// Find left base of a peak at i (minimum to next higher peak)
	// - Window wlen gives number of points to search
	// - Window is centered on the peak at i
	// - If wlen = 0, entire signal is used
	ptrdiff_t left_base(ptrdiff_t i, ptrdiff_t wlen = 0) const noexcept
	{
		assert(is_peak(i));
		ptrdiff_t wlo = wlen > 0 ? i - (wlen / 2) : 0;
		ptrdiff_t base = clamp(i - 1, 0, ssize() - 1);
		for ( ptrdiff_t j = base; j > 0 && j >= wlo; --j )
		{
			if ( y[j] < y[base] )
				base = j;
			if ( y[j] > y[i] )
				break;
		}
		return base;
	}

	// Find right base of a peak at i (minimum to next higher peak)
	// - Window wlen gives number of points to search
	// - Window is centered on the peak at i
	// - If wlen = 0, entire signal is used
	ptrdiff_t right_base(ptrdiff_t i, ptrdiff_t wlen = 0) const noexcept
	{
		assert(is_peak(i));
		ptrdiff_t whi = wlen > 0 ? i + (wlen / 2) : ssize() - 1;
		ptrdiff_t base = clamp(i + 1, 0, ssize() - 1);
		for ( ptrdiff_t j = base; j < ssize() - 1 && j <= whi; ++j )
		{
			if ( y[j] < y[base] )
				base = j;
			if ( y[j] > y[i] )
				break;
		}
		return base;
	}

	// Find left intersection at a fraction of the max of peak i
	template<Num T = double>
	T left_ips(ptrdiff_t i, double fmax = 0.5) const noexcept
	{
		assert(is_peak(i));
		T yf = fmax * y[i];
		if ( yf > 0 )
		{
			while ( i > 0 )
			{
				T y0 = y[i - 1];
				T y1 = y[i];
				if ( y0 <= yf && yf <= y1 )
				{
					T t = (yf - y0) / (y1 - y0);
					return x[i - 1] + (t * (x[i] - x[i - 1]));
				}
				else
					--i;
			}
		}
		return x[i];
	}

	// Find right intersection at a fraction of the max of peak i
	template<Num T = double>
	T right_ips(ptrdiff_t i, double fmax = 0.5) const noexcept
	{
		assert(is_peak(i));
		T yf = fmax * y[i];
		if ( yf > 0 )
		{
			while ( i < ssize() - 1 )
			{
				T y0 = y[i];
				T y1 = y[i + 1];
				if ( y0 >= yf && yf >= y1 )
				{
					T t = (yf - y0) / (y1 - y0);
					return x[i] + (t * (x[i + 1] - x[i]));
				}
				else
					++i;
			}
		}
		return x[i];
	}

	// Get global noise level
	template<Num T = double>
	T noise(Noise method) const noexcept
	{
		switch(method)
		{
			case DiffMAD: return noise<DiffMAD,T>(0, ssize() - 1);
			case SmoothSD: return noise<SmoothSD,T>(0, ssize() - 1);
			case SmoothMAD: return noise<SmoothMAD,T>(0, ssize() - 1);
		}
	}

	// Get noise level at a peak
	template<Num T = double>
	T noise(ptrdiff_t i, Noise method, ptrdiff_t wlen = 0) const noexcept
	{
		if ( wlen == 0 )
			return noise(method);
		else
		{
			ptrdiff_t lo = clamp(i - wlen / 2, 0, ssize() - 1);
			ptrdiff_t hi = clamp(i + wlen / 2, 0, ssize() - 1);
			switch(method)
			{
				case DiffMAD: return noise<DiffMAD,T>(lo, hi);
				case SmoothSD: return noise<SmoothSD,T>(lo, hi);
				case SmoothMAD: return noise<SmoothMAD,T>(lo, hi);
			}
		}
	}

	// Get noise level in a region
	template<Noise Method, Num T = double>
	T noise(ptrdiff_t lo, ptrdiff_t hi) const
	{
		auto ys = coerce<T>(slice(y, {lo, hi + 1}));
		if constexpr ( Method == DiffMAD )
		{
			auto dy = shift(ys, 1) - ys;
			auto mdy = mean(mask(dy));
			return mean(mask(abs(ys - mdy)));
		}
		else if constexpr ( Method == SmoothSD )
		{
			auto noise = mask(convolve(ys, seq{1, k}) - ys);
			return std::sqrt(var(noise));
		}
		else if constexpr ( Method == SmoothMAD )
		{
			auto noise = mask(convolve(ys, seq{1, k}) - ys);
			return qmad(noise, qmedian(noise));
		}
		else
			static_assert(dependent_false_t<T>, "unsupported noise method");
	}

	// Get indices of peaks and copy into index
	template<Num Index>
	ptrdiff_t index_into(vec<Index> index) const noexcept
	{
		ptrdiff_t n = 0;
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) )
				index[n++] = i;
		}
		return n;
	}

	// Get snrs of peaks and copy into output vectors
	template<Num Index, Num T = double>
	ptrdiff_t snrs_into(
		vec<Index> index,
		vec<Index> left_end,
		vec<Index> right_end,
		vec<T> snrs,
		const Noise method,
		const ptrdiff_t wlen = 0) const noexcept
	{
		ptrdiff_t n = 0;
		T global_noise = wlen > 0 ? na_value<T>() : noise(method);
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) ) {
				index[n] = i;
				T height = coerce_cast<T>(y[i]);
				left_end[n] = this->left_end(i);
				right_end[n] = this->right_end(i);
				if ( wlen > 0 )
					snrs[n] = snr(i, method, wlen);
				else
					snrs[n] = height / global_noise;
				++n;
			}
		}
		return n;
	}

	// Get prominences of peaks and copy into output vectors
	template<Num Index, Num T = double>
	ptrdiff_t prominences_into(
		vec<Index> index,
		vec<Index> left_base,
		vec<Index> right_base,
		vec<T> prominences,
		const ptrdiff_t wlen = 0) const noexcept
	{
		ptrdiff_t n = 0;
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) ) {
				index[n] = i;
				left_base[n] = this->left_base(i, wlen);
				right_base[n] = this->right_base(i, wlen);
				prominences[n] = prominence<T>(i, left_base[n], right_base[n]);
				++n;
			}
		}
		return n;
	}

	// Get widths of peaks and copy into output vectors
	template<Num Index, Num T = double>
	ptrdiff_t widths_into(
		vec<Index> index,
		vec<T> left_ips,
		vec<T> right_ips,
		vec<T> widths,
		const double fmax = 0.5) const noexcept
	{
		ptrdiff_t n = 0;
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) ) {
				index[n] = i;
				left_ips[n] = this->left_ips<T>(i, fmax);
				right_ips[n] = this->right_ips<T>(i, fmax);
				widths[n] = right_ips[n] - left_ips[n];
				++n;
			}
		}
		return n;
	}

	// Get areas of peaks and copy into output vectors
	template<Num Index, Num T = double>
	ptrdiff_t areas_into(
		vec<Index> index,
		vec<Index> left_end,
		vec<Index> right_end,
		vec<T> areas) const noexcept
	{
		ptrdiff_t n = 0;
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) ) {
				index[n] = i;
				left_end[n] = this->left_end(i);
				right_end[n] = this->right_end(i);
				areas[n] = area<T>(left_end[n], right_end[n]);
				++n;
			}
		}
		return n;
	}

	// Get peaks summary and copy into output vectors
	template<Num Index, Num T = double>
	ptrdiff_t summary_into(
		vec<Index> index,
		vec<T> snrs,
		vec<T> maxs,
		vec<T> sums,
		vec<T> areas,
		vec<T> widths,
		vec<T> centroids,
		const Noise method,
		const ptrdiff_t wlen = 0,
		const double fmax = 0.5) const
	{
		ptrdiff_t n = 0;
		T global_noise = wlen > 0 ? na_value<T>() : noise(method);
		for ( ptrdiff_t i = 0; i < ssize(); ++i )
		{
			if ( is_peak(i) ) {
				index[n] = i;
				T height = coerce_cast<T>(y[i]);
				ptrdiff_t lo = this->left_end(i);
				ptrdiff_t hi = this->right_end(i);
				if ( wlen > 0 )
					snrs[n] = snr(i, method, wlen);
				else
					snrs[n] = height / global_noise;
				maxs[n] = height;
				sums[n] = sum(lo, hi);
				areas[n] = area(lo, hi);
				widths[n] = width(i, fmax);
				centroids[n] = centroid(lo, hi);
				++n;
			}
		}
		return n;
	}
};

template<Num U, Num V, Num Index>
struct peaks_counts
{
	vec<Index> counts;    // out
	vecs_pack<U,Index> y; // in
	vecs_pack<V,Index> x; // in
	int k;                // in

	ptrdiff_t ssize() const { return counts.ssize(); }

	void operator()(bounds b, task ctx)
	{
		for ( ptrdiff_t i = b.start; i < b.stop; ++i )
		{
			counts[i] = peaks{y.get(i), x.get(i), k}.count();
		}
	}
};

template<Num U, Num V, Num Index, Num T = double>
struct peaks_summaries
{
	vecs_pack<Index,Index> index; // out
	vecs_pack<T,Index> snrs;      // out
	vecs_pack<T,Index> maxs;      // out
	vecs_pack<T,Index> sums;      // out
	vecs_pack<T,Index> areas;     // out
	vecs_pack<T,Index> widths;    // out
	vecs_pack<T,Index> centroids; // out
	vecs_pack<U,Index> y;         // in
	vecs_pack<V,Index> x;         // in
	int k;                        // in
	Noise method;                 // in
	ptrdiff_t wlen = 0;           // in
	double fmax = 0.5;            // in

	ptrdiff_t ssize() const { return index.ssize(); }

	void operator()(bounds b, task ctx)
	{
		for ( ptrdiff_t i = b.start; i < b.stop; ++i )
		{
			peaks{y.get(i), x.get(i), k}
				.summary_into(
					index.get(i),
					snrs.get(i),
					maxs.get(i),
					sums.get(i),
					areas.get(i),
					widths.get(i),
					centroids.get(i),
					method,
					wlen,
					fmax);
		}
	}
};

#endif // CARDINAL_CORE_PEAKS
