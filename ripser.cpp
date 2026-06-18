/*

 Ripser: a lean C++ code for computation of Vietoris-Rips persistence barcodes

 MIT License

 Copyright (c) 2015–2021 Ulrich Bauer

 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in all
 copies or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 SOFTWARE.

 You are under no obligation whatsoever to provide any bug fixes, patches, or
 upgrades to the features, functionality or performance of the source code
 ("Enhancements") to anyone; however, if you choose to make your Enhancements
 available either publicly, or directly to the author of this software, without
 imposing a separate written license agreement for such Enhancements, then you
 hereby grant the following license: a non-exclusive, royalty-free perpetual
 license to install, use, modify, prepare derivative works, incorporate into
 other computer software, distribute, and sublicense such enhancements or
 derivative works thereof, in binary and source code form.

*/

//#define USE_COEFFICIENTS

//#define INDICATE_PROGRESS
#define PRINT_PERSISTENCE_PAIRS

//#define USE_ROBINHOOD_HASHMAP

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <unordered_map>
#include <stack>

#ifdef USE_ROBINHOOD_HASHMAP

#include "robin-hood-hashing/src/include/robin_hood.h"

template <class Key, class T, class H, class E>
using hash_map = robin_hood::unordered_map<Key, T, H, E>;
template <class Key> using hash = robin_hood::hash<Key>;

#else

template <class Key, class T, class H, class E> using hash_map = std::unordered_map<Key, T, H, E>;
template <class Key> using hash = std::hash<Key>;

#endif

typedef float value_t;
typedef int64_t index_t;
typedef uint16_t coefficient_t;

#ifdef INDICATE_PROGRESS
static const std::chrono::milliseconds time_step(40);
#endif

#ifndef AP_METHOD
#define AP_METHOD 0
#endif

static const std::string clear_line("\r\033[K");

static const size_t num_coefficient_bits = 8;

static const index_t max_simplex_index =
    (index_t(1) << (8 * sizeof(index_t) - 1 - num_coefficient_bits)) - 1;

void check_overflow(index_t i) {
	if
#ifdef USE_COEFFICIENTS
	    (i > max_simplex_index)
#else
	    (i < 0)
#endif
		throw std::overflow_error("simplex index " + std::to_string((uint64_t)i) +
		                          " in filtration is larger than maximum index " +
		                          std::to_string(max_simplex_index));
}

class binomial_coeff_table {
	std::vector<std::vector<index_t>> B;
	

public:
	binomial_coeff_table(index_t n, index_t k) : B(k + 1, std::vector<index_t>(n + 1, 0)) {
		for (index_t i = 0; i <= n; ++i) {
			B[0][i] = 1;
			for (index_t j = 1; j < std::min(i, k + 1); ++j)
				B[j][i] = B[j - 1][i - 1] + B[j][i - 1];
			if (i <= k) B[i][i] = 1;
			check_overflow(B[std::min(i >> 1, k)][i]);
		}
	}

	index_t operator()(index_t n, index_t k) const {
		if (k < B.size() && n < B[k].size() && n >= k - 1)
			return B[k][n];
		return 0;
	}
};

bool is_prime(const coefficient_t n) {
	if (!(n & 1) || n < 2) return n == 2;
	for (coefficient_t p = 3; p <= n / p; p += 2)
		if (!(n % p)) return false;
	return true;
}

std::vector<coefficient_t> multiplicative_inverse_vector(const coefficient_t m) {
	std::vector<coefficient_t> inverse(m);
	inverse[1] = 1;
	// m = a * (m / a) + m % a
	// Multipying with inverse(a) * inverse(m % a):
	// 0 = inverse(m % a) * (m / a) + inverse(a)  (mod m)
	for (coefficient_t a = 2; a < m; ++a) inverse[a] = m - (inverse[m % a] * (m / a)) % m;
	return inverse;
}

#ifdef USE_COEFFICIENTS

struct entry_t {
	index_t index : 8 * sizeof(index_t) - num_coefficient_bits;
	coefficient_t coefficient : num_coefficient_bits;
	entry_t(index_t _index, coefficient_t _coefficient)
	    : index(_index), coefficient(_coefficient) {}
	entry_t(index_t _index) : index(_index), coefficient(0) {}
	entry_t() : index(0), coefficient(0) {}
};

static_assert(sizeof(entry_t) == sizeof(index_t), "size of entry_t is not the same as index_t");

entry_t make_entry(index_t i, coefficient_t c) { return entry_t(i, c); }
index_t get_index(const entry_t& e) { return e.index; }
index_t get_coefficient(const entry_t& e) { return e.coefficient; }
void set_coefficient(entry_t& e, const coefficient_t c) { e.coefficient = c; }

std::ostream& operator<<(std::ostream& stream, const entry_t& e) {
	stream << get_index(e) << ":" << get_coefficient(e);
	return stream;
}

#else

typedef index_t entry_t;
const index_t get_index(const entry_t& i) { return i; }
index_t get_coefficient(const entry_t& i) { return 1; }
entry_t make_entry(index_t _index, coefficient_t _value) { return entry_t(_index); }
void set_coefficient(entry_t& e, const coefficient_t c) {}

#endif

const entry_t& get_entry(const entry_t& e) { return e; }
#ifdef INORDER
typedef std::tuple<value_t, index_t, index_t> diameter_index_t;
value_t get_diameter(const diameter_index_t& i) { return std::get<0>(i); }
index_t get_index(const diameter_index_t& i) { return std::get<1>(i); }
index_t get_longedge(const diameter_index_t& i) { return std::get<2>(i); }
#else
typedef std::pair<value_t, index_t> diameter_index_t;
value_t get_diameter(const diameter_index_t& i) { return i.first; }
index_t get_index(const diameter_index_t& i) { return i.second; }
#endif

#ifdef INORDER
typedef std::tuple<index_t, value_t, index_t> index_diameter_t;
index_t get_index(const index_diameter_t& i) { return std::get<0>(i); }
value_t get_diameter(const index_diameter_t& i) { return std::get<1>(i); }
index_t get_longedge(const index_diameter_t& i) { return std::get<2>(i); }
#else
typedef std::pair<index_t, value_t> index_diameter_t;
index_t get_index(const index_diameter_t& i) { return i.first; }
value_t get_diameter(const index_diameter_t& i) { return i.second; }
#endif

#ifdef INORDER
struct diameter_entry_t : std::tuple<value_t, entry_t, index_t> {
	diameter_entry_t(value_t _diameter, index_t _index, coefficient_t _coefficient, index_t _longedge)
	    : std::tuple<value_t,entry_t,index_t>(_diameter, make_entry(_index, _coefficient), _longedge) {}
//	diameter_entry_t(value_t _diameter, index_t _index, coefficient_t _coefficient)
//	    : diameter_entry_t(_diameter, _index, _coefficient, -1) {}
	diameter_entry_t(const diameter_index_t& _diameter_index, coefficient_t _coefficient)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       get_index(_diameter_index),
						   _coefficient,
	                       get_longedge(_diameter_index)) {}
	diameter_entry_t(const diameter_index_t& _diameter_index)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       get_index(_diameter_index),
	                       0,
	                       get_longedge(_diameter_index)) {}
	diameter_entry_t(const index_t& _index) : diameter_entry_t(0, _index, 0, -1) {}
	diameter_entry_t() : diameter_entry_t(0, 0, 0, -1) {}
};

const entry_t& get_entry(const diameter_entry_t& p) { return std::get<1>(p); }
entry_t& get_entry(diameter_entry_t& p) { return std::get<1>(p); }
const index_t get_index(const diameter_entry_t& p) { return get_index(get_entry(p)); }
const coefficient_t get_coefficient(const diameter_entry_t& p) {
	return get_coefficient(get_entry(p));
}
const value_t& get_diameter(const diameter_entry_t& p) { return std::get<0>(p); }
void set_coefficient(diameter_entry_t& p, const coefficient_t c) {
	set_coefficient(get_entry(p), c);
}
const index_t get_longedge(const diameter_entry_t& p) { return std::get<2>(p); }
#else
struct diameter_entry_t : std::pair<value_t, entry_t> {
	using std::pair<value_t, entry_t>::pair;
	diameter_entry_t(value_t _diameter, index_t _index, coefficient_t _coefficient)
	    : diameter_entry_t(_diameter, make_entry(_index, _coefficient)) {}
	diameter_entry_t(const diameter_index_t& _diameter_index, coefficient_t _coefficient)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       make_entry(get_index(_diameter_index), _coefficient)) {}
	diameter_entry_t(const diameter_index_t& _diameter_index)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       make_entry(get_index(_diameter_index), 0)) {}
	diameter_entry_t(const index_t& _index) : diameter_entry_t(0, _index, 0) {}
};

const entry_t& get_entry(const diameter_entry_t& p) { return p.second; }
entry_t& get_entry(diameter_entry_t& p) { return p.second; }
const index_t get_index(const diameter_entry_t& p) { return get_index(get_entry(p)); }
const coefficient_t get_coefficient(const diameter_entry_t& p) {
	return get_coefficient(get_entry(p));
}
const value_t& get_diameter(const diameter_entry_t& p) { return p.first; }
void set_coefficient(diameter_entry_t& p, const coefficient_t c) {
	set_coefficient(get_entry(p), c);
}
#endif

template <typename Entry> struct greater_diameter_or_smaller_index_comp {
	bool operator()(const Entry& a, const Entry& b) {
		return greater_diameter_or_smaller_index(a, b);
	}
};

template <typename Entry> bool greater_diameter_or_smaller_index(const Entry& a, const Entry& b) {
	return (get_diameter(a) > get_diameter(b)) ||
	       ((get_diameter(a) == get_diameter(b)) && (get_index(a) < get_index(b)));
}

enum compressed_matrix_layout { LOWER_TRIANGULAR, UPPER_TRIANGULAR };

template <compressed_matrix_layout Layout> struct compressed_distance_matrix {
	std::vector<value_t> distances;
	std::vector<value_t*> rows;

	compressed_distance_matrix(std::vector<value_t>&& _distances)
	    : distances(std::move(_distances)), rows((1 + std::sqrt(1 + 8 * distances.size())) / 2) {
		assert(distances.size() == size() * (size() - 1) / 2);
		init_rows();
	}

	template <typename DistanceMatrix>
	compressed_distance_matrix(const DistanceMatrix& mat)
	    : distances(mat.size() * (mat.size() - 1) / 2), rows(mat.size()) {
		init_rows();

		for (size_t i = 1; i < size(); ++i)
			for (size_t j = 0; j < i; ++j) rows[i][j] = mat(i, j);
	}

	value_t operator()(const index_t i, const index_t j) const;
	size_t size() const { return rows.size(); }
	void init_rows();
};

typedef compressed_distance_matrix<LOWER_TRIANGULAR> compressed_lower_distance_matrix;
typedef compressed_distance_matrix<UPPER_TRIANGULAR> compressed_upper_distance_matrix;

template <> void compressed_lower_distance_matrix::init_rows() {
	value_t* pointer = &distances[0];
	for (size_t i = 1; i < size(); ++i) {
		rows[i] = pointer;
		pointer += i;
	}
}

template <> void compressed_upper_distance_matrix::init_rows() {
	value_t* pointer = &distances[0] - 1;
	for (size_t i = 0; i < size() - 1; ++i) {
		rows[i] = pointer;
		pointer += size() - i - 2;
	}
}

template <>
value_t compressed_lower_distance_matrix::operator()(const index_t i, const index_t j) const {
	return i == j ? 0 : i < j ? rows[j][i] : rows[i][j];
}

template <>
value_t compressed_upper_distance_matrix::operator()(const index_t i, const index_t j) const {
	return i == j ? 0 : i > j ? rows[j][i] : rows[i][j];
}

struct sparse_distance_matrix {
	std::vector<std::vector<index_diameter_t>> neighbors;
#ifdef INORDER
	std::vector<std::vector<index_diameter_t>> sorted_neighbors;
#endif
	index_t num_edges;

	sparse_distance_matrix(std::vector<std::vector<index_diameter_t>>&& _neighbors,
	                       index_t _num_edges)
	    : neighbors(std::move(_neighbors)),
#ifdef INORDER
	      sorted_neighbors(neighbors.size()),
#endif
	      num_edges(_num_edges) {
#ifdef INORDER
		for(size_t i = 0; i < size(); i++) {
			sorted_neighbors[i].resize(size());
			std::copy(neighbors[i].begin(), neighbors[i].end(), sorted_neighbors[i].begin());
			std::sort(sorted_neighbors[i].rbegin(), sorted_neighbors[i].rend(), greater_diameter_or_smaller_index<index_diameter_t>);
		}
#endif
	}

	template <typename DistanceMatrix>
	sparse_distance_matrix(const DistanceMatrix& mat, const value_t threshold)
	    : neighbors(mat.size()), num_edges(0) {
#ifdef INORDER
		sorted_neighbors.reserve(size());
#endif
		for (size_t i = 0; i < size(); ++i) {
#ifdef INORDER
			sorted_neighbors.emplace_back();
			sorted_neighbors[i].reserve(size());
#endif
			for (size_t j = 0; j < size(); ++j) {
				if (i != j) {
					auto d = mat(i, j);
					if (d <= threshold) {
						++num_edges;
#ifdef INORDER
						neighbors[i].push_back({j, d, -1});
						sorted_neighbors[i].push_back({j, d, -1});
#else
						neighbors[i].push_back({j, d});
#endif
					}
				}
			}
#ifdef INORDER
			std::sort(sorted_neighbors[i].rbegin(), sorted_neighbors[i].rend(),
			          greater_diameter_or_smaller_index<index_diameter_t>);
#endif
		}
	}

	value_t operator()(const index_t i, const index_t j) const {
		auto neighbor =
		    std::lower_bound(neighbors[i].begin(), neighbors[i].end(),
#ifdef INORDER
		                     index_diameter_t {j, 0, -1}
#else
		                     index_diameter_t{j, 0}
#endif
 );
		return (neighbor != neighbors[i].end() && get_index(*neighbor) == j)
		           ? get_diameter(*neighbor)
		           : std::numeric_limits<value_t>::infinity();
	}

	size_t size() const { return neighbors.size(); }
};

struct euclidean_distance_matrix {
	std::vector<std::vector<value_t>> points;

	euclidean_distance_matrix(std::vector<std::vector<value_t>>&& _points)
	    : points(std::move(_points)) {
		for (auto p : points) { assert(p.size() == points.front().size()); }
	}

	value_t operator()(const index_t i, const index_t j) const {
		assert(i < points.size());
		assert(j < points.size());
		return std::sqrt(std::inner_product(
		    points[i].begin(), points[i].end(), points[j].begin(), value_t(), std::plus<value_t>(),
		    [](value_t u, value_t v) { return (u - v) * (u - v); }));
	}

	size_t size() const { return points.size(); }
};

class union_find {
	std::vector<index_t> parent;
	std::vector<uint8_t> rank;

public:
	union_find(const index_t n) : parent(n), rank(n, 0) {
		for (index_t i = 0; i < n; ++i) parent[i] = i;
	}

	index_t find(index_t x) {
		index_t y = x, z;
		while ((z = parent[y]) != y) y = z;
		while ((z = parent[x]) != y) {
			parent[x] = y;
			x = z;
		}
		return z;
	}

	void link(index_t x, index_t y) {
		if ((x = find(x)) == (y = find(y))) return;
		if (rank[x] > rank[y])
			parent[y] = x;
		else {
			parent[x] = y;
			if (rank[x] == rank[y]) ++rank[y];
		}
	}
};

template <typename T> T begin(std::pair<T, T>& p) { return p.first; }
template <typename T> T end(std::pair<T, T>& p) { return p.second; }

template <typename ValueType> class compressed_sparse_matrix {
	std::vector<size_t> bounds;
	std::vector<ValueType> entries;

	typedef typename std::vector<ValueType>::iterator iterator;
	typedef std::pair<iterator, iterator> iterator_pair;

public:
	size_t size() const { return bounds.size(); }

	iterator_pair subrange(const index_t index) {
		return {entries.begin() + (index == 0 ? 0 : bounds[index - 1]),
		        entries.begin() + bounds[index]};
	}

	void append_column() { bounds.push_back(entries.size()); }

	void push_back(const ValueType e) {
		assert(0 < size());
		entries.push_back(e);
		++bounds.back();
	}
};

template <class Predicate>
index_t get_max(index_t top, const index_t bottom, const Predicate pred) {
	if (!pred(top)) {
		index_t count = top - bottom;
		while (count > 0) {
			index_t step = count >> 1, mid = top - step;
			if (!pred(mid)) {
				top = mid - 1;
				count -= step + 1;
			} else
				count = step;
		}
	}
	return top;
}

template <typename DistanceMatrix> class ripser {
	const DistanceMatrix dist;
	const index_t n, dim_max;
	const value_t threshold;
	const float ratio;
	const coefficient_t modulus;
	const binomial_coeff_table binomial_coeff;
	const std::vector<coefficient_t> multiplicative_inverse;
	mutable std::vector<diameter_entry_t> cofacet_entries;
	mutable std::vector<index_t> vertices;

	struct entry_hash {
		std::size_t operator()(const entry_t& e) const { return hash<index_t>()(::get_index(e)); }
	};

	struct equal_index {
		bool operator()(const entry_t& e, const entry_t& f) const {
			return ::get_index(e) == ::get_index(f);
		}
	};

	typedef hash_map<entry_t, size_t, entry_hash, equal_index> entry_hash_map;

public:
	ripser(DistanceMatrix&& _dist, index_t _dim_max, value_t _threshold, float _ratio,
	       coefficient_t _modulus)
	    : dist(std::move(_dist)), n(dist.size()),
	      dim_max(std::min(_dim_max, index_t(dist.size() - 2))), threshold(_threshold),
	      ratio(_ratio), modulus(_modulus), binomial_coeff(n, dim_max + 2),
	      multiplicative_inverse(multiplicative_inverse_vector(_modulus)) {}

	index_t get_max_vertex(const index_t idx, const index_t k, const index_t n) const {
		return get_max(n, k - 1, [&](index_t w) -> bool { return (binomial_coeff(w, k) <= idx); });
	}

	index_t get_edge_index(const index_t i, const index_t j) const {
		return binomial_coeff(i, 2) + j;
	}

	template <typename OutputIterator>
	OutputIterator get_simplex_vertices(index_t idx, const index_t dim, index_t n,
	                                    OutputIterator out) const {
		--n;
		for (index_t k = dim + 1; k > 1; --k) {
			n = get_max_vertex(idx, k, n);
			*out++ = n;
			idx -= binomial_coeff(n, k);
		}
		*out = idx;
		return out;
	}

	value_t compute_diameter(const index_t index, const index_t dim) const {
		value_t diam = -std::numeric_limits<value_t>::infinity();

		vertices.resize(dim + 1);
		get_simplex_vertices(index, dim, dist.size(), vertices.rbegin());

		for (index_t i = 0; i <= dim; ++i)
			for (index_t j = 0; j < i; ++j) {
				diam = std::max(diam, dist(vertices[i], vertices[j]));
			}
		return diam;
	}

#ifdef INORDER
	index_t compute_longedge(const std::vector<index_t> vertices, value_t diameter) const {
		// we were given a simplex without a designated edge
		// ...likely from a boundary-computation
		value_t maxseen = -1;
		index_t vseen = -1;
		index_t wseen = -1;
		for(auto vit = vertices.begin(); vit != vertices.end(); vit++) {
			for(auto wit = vertices.begin(); wit != vit; wit ++) {
				if(vit != wit) { // just skip when they point to the same thing
					if((std::isfinite(dist(*vit, *wit))) && (dist(*vit, *wit) > maxseen)) {
						vseen = *vit;
						wseen = *wit;
					}
					if(dist(*vit, *wit) == diameter) {
						return get_edge_index(std::max(*vit, *wit), std::min(*vit, *wit));
					}
				}
			}
		}
		return get_edge_index(std::max(vseen, wseen), std::min(vseen, wseen));
	}
#endif

	class simplex_coboundary_enumerator;

#ifdef INORDER
	class simplex_top_coboundary_enumerator {
		index_t idx_below, idx_above, j, k;
		std::vector<index_t> vertices;
		std::vector<index_t> longedge;
		std::vector<value_t> distances;
		index_t lastindex;
		diameter_entry_t simplex;
		index_t dim;
		const coefficient_t modulus;
		const binomial_coeff_table& binomial_coeff;
		const ripser& parent;

	public:
		simplex_top_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
		                                  const ripser& _parent)
		    : dim(_dim), modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
		      parent(_parent) {
			if (get_index(_simplex) != -1)
				parent.get_simplex_vertices(get_index(_simplex), _dim, parent.n, vertices.rbegin());
			if (get_longedge(_simplex) != -1)
				parent.get_simplex_vertices(get_longedge(_simplex), 1, parent.n, longedge.rbegin());
			else
				parent.get_simplex_vertices(parent.compute_longedge(vertices, get_diameter(_simplex)), 1, parent.n, longedge.rbegin());
		}

		simplex_top_coboundary_enumerator(const ripser& _parent)
		    : modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
		      parent(_parent) {}

		void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
			idx_below = get_index(_simplex);
			idx_above = 0;
			j = parent.n - 1;
			dim = _dim;
			k = dim + 1;
			simplex = _simplex;
			vertices.resize(dim + 1);
			distances.resize(dim + 1);
			longedge.resize(2);
			parent.get_simplex_vertices(get_index(_simplex), dim, parent.n, vertices.rbegin());
			if(get_longedge(simplex) == -1) {
				parent.get_simplex_vertices(parent.compute_longedge(vertices, get_diameter(simplex)), 1, parent.n, longedge.rbegin());
			} else {
				parent.get_simplex_vertices(get_longedge(simplex), 1, parent.n, longedge.rbegin());
			}
			// edge case where if the last vertex _is_ already in the simplex, idx_below and idx_above don't
			// get properly adjusted in has_next
			if(j == vertices[dim]) {
				idx_below -= binomial_coeff(j, k);
				idx_above += binomial_coeff(j, k+1);
				k--;
				j--;
				if(j == vertices[dim-1]) {
					idx_below -= binomial_coeff(j, k);
					idx_above += binomial_coeff(j, k+1);
					k--;
					j--;
				}
			}
			lastindex = vertices[dim];
			if ((dim >= 1) && (longedge[1] == vertices[dim])) lastindex = vertices[dim - 1];
			if ((dim >= 1) && (longedge[1] == vertices[dim]) && (longedge[0] == vertices[dim - 1])) {
				if (dim >= 2)
					lastindex = vertices[dim - 2];
				else
					lastindex = -1;
			}
		}

		bool is_valid() {
			if(j < 0) return false;
			if(j < lastindex) return false;
			if(dim < 1) return true;
			for (index_t i = 0; i < dim + 1; i++) {
				if(j == get_index(vertices[i])) return false;
				distances[i] = parent.dist(j, get_index(vertices[i]));
				if(distances[i] > get_diameter(simplex)) return false;
			}
			if (j > vertices[dim]) {
				return std::all_of(distances.begin(), distances.end(),
				[this](value_t d) { return d <= get_diameter(simplex); }); // case 1
			} else if ((vertices[dim] > j) && (j > vertices[dim-1])) {
				return (distances[dim] <= get_diameter(simplex)) &&
					std::all_of(distances.begin(), --distances.end(),
					[this](value_t d) { return d < get_diameter(simplex); }); // case 2
			} else if ((vertices[dim-1] > j) && (j > lastindex)) {
				return std::all_of(distances.begin(), distances.end(),
				[this](value_t d) { return d < get_diameter(simplex); }); // case 3
			}
			else
				return false;
		}

		bool has_next() {
			while ((j > lastindex) && !is_valid()) {
				j--;
				if(j == vertices[dim]) {
					idx_below -= binomial_coeff(j, k);
					idx_above += binomial_coeff(j, k+1);
					k--;
					j--;
				}
				if((dim >= 1) && (j == vertices[dim-1])) {
					idx_below -= binomial_coeff(j, k);
					idx_above += binomial_coeff(j, k+1);
					k--;
					j--;
				}
			}
			return is_valid();
		}

		diameter_entry_t next() {
			value_t cofacet_diameter = get_diameter(simplex);
			index_t longedge_index = get_longedge(simplex);
			index_t cofacet_index = idx_above + binomial_coeff(j--, k + 1) + idx_below;
			if(j == vertices[dim]) {
				idx_below -= binomial_coeff(j, k);
				idx_above += binomial_coeff(j, k+1);
				k--;
				j--;
			}
			if((dim >= 1) && (j == vertices[dim-1])) {
				idx_below -= binomial_coeff(j, k);
				idx_above += binomial_coeff(j, k+1);
				k--;
				j--;
			}
			coefficient_t cofacet_coefficient =
			    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
			return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient, longedge_index);
		}
	};
#endif

	class simplex_boundary_enumerator {
	private:
		index_t idx_below, idx_above, j, k;
		diameter_entry_t simplex;
		index_t dim;
#ifdef INORDER
		std::vector<index_t> longedge;
		std::vector<index_t> vertices;
#endif
		const coefficient_t modulus;
		const binomial_coeff_table& binomial_coeff;
		const ripser& parent;

	public:
		simplex_boundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
		                            const ripser& _parent)
		    : idx_below(get_index(_simplex)), idx_above(0), j(_parent.n - 1), k(_dim),
		      simplex(_simplex),
#ifdef INORDER
		      longedge(2),
#endif
		      modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
		      parent(_parent) {}

		simplex_boundary_enumerator(const index_t _dim, const ripser& _parent)
		    : simplex_boundary_enumerator(-1, _dim, _parent) {}

		void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
			idx_below = get_index(_simplex);
			idx_above = 0;
			j = parent.n - 1;
			k = _dim;
			simplex = _simplex;
			dim = _dim;
#ifdef INORDER
			longedge.resize(2);
			parent.get_simplex_vertices(get_longedge(simplex), 1, parent.n, longedge.begin());
#endif

		}

		bool has_next() { return (k >= 0); }

		diameter_entry_t next() {
			j = parent.get_max_vertex(idx_below, k + 1, j);

			index_t face_index = idx_above - binomial_coeff(j, k + 1) + idx_below;

#ifdef INORDER
			value_t face_diameter = get_diameter(simplex);
			index_t face_longedge = get_longedge(simplex);
			if((j == longedge[0]) || (j == longedge[1])) {
				face_diameter = parent.compute_diameter(face_index, dim-1);
				vertices.resize(dim);
				parent.get_simplex_vertices(face_index, dim-1, parent.n, vertices.rbegin());
				if(dim > 1)
					face_longedge = parent.compute_longedge(vertices, face_diameter);
			}
#else
			value_t face_diameter = parent.compute_diameter(face_index, dim - 1);
#endif

			coefficient_t face_coefficient =
			    (k & 1 ? -1 + modulus : 1) * get_coefficient(simplex) % modulus;

			idx_below -= binomial_coeff(j, k + 1);
			idx_above += binomial_coeff(j, k);

			--k;
#ifdef INORDER
			return diameter_entry_t(face_diameter, face_index, face_coefficient, face_longedge);
#else
			return diameter_entry_t(face_diameter, face_index, face_coefficient);
#endif
		}
	};

#ifdef INORDER
	template<class Out>
	const Out neighborhood(value_t threshold, index_t vertex,
													  Out out) const {
		for(index_t i = 0; i < n; i++) {
			if(dist(i, vertex) < threshold)
				*out++ = i;
		}
		return out;
	}

	class intersection_top_coboundary_enumerator {
	public:
		std::vector<index_t> neighbors;
		std::vector<index_t>::const_reverse_iterator neighbor_it;
		std::vector<index_t> vertices;
		std::vector<index_t> longedge;
		diameter_entry_t simplex;
		index_t dim;
		index_t lastindex;
		const ripser& parent;

		intersection_top_coboundary_enumerator(diameter_entry_t _simplex, index_t _dim, const std::vector<index_t>& _neighbors, const ripser& _parent)
		: neighbors(_neighbors.size()), simplex(_simplex), dim(_dim), parent(_parent) {
			vertices.resize(dim+1);
			parent.get_simplex_vertices(get_index(simplex), dim, parent.n, vertices.rbegin());
			longedge.resize(2);
			parent.get_simplex_vertices(get_longedge(simplex), 1, parent.n, longedge.rbegin());

			lastindex = vertices[dim];
			if(longedge[1] == vertices[dim]) {
				lastindex = vertices[dim - 1];
				if(longedge[0] == vertices[dim-1]) {
					if(dim > 1) lastindex = vertices[dim-2];
					else lastindex = -1;
				}
			}

			neighbors.clear();
			for(index_t j : _neighbors) {
				if(j <= lastindex) continue;

				if(j > vertices[dim]) {
					neighbors.push_back(j);
					continue;
				} else if (longedge[1] == vertices[dim]) {
					if(j > vertices[dim-1]) {
						if (parent.dist(j, vertices[dim]) > get_diameter(simplex))
							goto dont_add_this_one;
						for (index_t i = 0; i < dim; i++) {
							if (parent.dist(vertices[i], j) >= get_diameter(simplex))
								goto dont_add_this_one;
						}
					}
					if(longedge[0] == vertices[0]) {
						if(j > lastindex) {
							for (index_t i = 0; i < dim+1; i++) {
								if (parent.dist(vertices[i], j) >= get_diameter(simplex))
									goto dont_add_this_one;
							}
						}
					}
					neighbors.push_back(j);
				}
				dont_add_this_one:;
			}
			neighbor_it = neighbors.rbegin();
		}

		bool has_next() {
			return neighbor_it != neighbors.rend();
		}

		std::pair<diameter_entry_t, index_t> next() {
			index_t j = *neighbor_it++;
			assert(j > lastindex);
			index_t newlongedge = get_longedge(simplex);
			if(newlongedge == -1) {
				if(dim == 1) newlongedge = get_index(simplex);
				else parent.compute_longedge(vertices, get_diameter(simplex));
			}
			if(j > vertices[dim]) {
				// no need to change long edge
				return {diameter_entry_t(get_diameter(simplex),
				                        get_index(simplex) + parent.binomial_coeff(j, dim+2),
				                        1,
				                        newlongedge),
					j};
			}
			if(j > vertices[dim-1]) {
				return {diameter_entry_t(get_diameter(simplex),
				                        get_index(simplex) - parent.binomial_coeff(vertices[dim], dim+1) + parent.binomial_coeff(vertices[dim], dim+2) + parent.binomial_coeff(j, dim+1),
				                        1,
				                        newlongedge),
				    j};
			}
			if(j > lastindex) {
				return {diameter_entry_t(get_diameter(simplex),
				                        get_index(simplex)
				                            - parent.binomial_coeff(vertices[dim], dim+1) + parent.binomial_coeff(vertices[dim], dim+2)
				                            - parent.binomial_coeff(vertices[dim-1], dim) + parent.binomial_coeff(vertices[dim-1], dim+1)
				                            + parent.binomial_coeff(j, dim),
				                        1,
				                        newlongedge),
					j};
			}
			return { diameter_entry_t(0, -1, 1, -1), -1 };
		}
	};

	class recursive_top_simplex_enumerator {
	private:
		std::stack<intersection_top_coboundary_enumerator> intersections;
		uint8_t target_dim;
		std::vector<diameter_entry_t> edges;
		std::vector<diameter_entry_t>::const_iterator edge_it;
		const ripser& parent;
	public:
		explicit recursive_top_simplex_enumerator(ripser& _parent)
			: intersections(),
		      target_dim(-1), edges(),
		      parent(_parent) {
			auto parent_edges = _parent.get_edges();
			edges.reserve(parent_edges.size());
			for(auto& e : parent_edges)
				edges.push_back(diameter_entry_t(e));
			std::sort(edges.begin(), edges.end(),
			          greater_diameter_or_smaller_index<diameter_index_t>);
		}

		void next_edge() {
			if((edge_it != edges.end()) && intersections.empty()) {
				std::vector<index_t> intersection;
				diameter_entry_t edge = diameter_entry_t(*edge_it++);
				std::vector<index_t> edge_vertices(2);
				parent.get_simplex_vertices(get_index(edge), 1, parent.n, edge_vertices.begin());
				std::vector<index_t> left_intersection, right_intersection;
				parent.neighborhood(get_diameter(edge), edge_vertices[0], std::back_inserter(left_intersection));
				parent.neighborhood(get_diameter(edge), edge_vertices[1], std::back_inserter(right_intersection));
				std::sort(left_intersection.begin(), left_intersection.end());
				std::sort(right_intersection.begin(), right_intersection.end());
				std::set_intersection(left_intersection.begin(), left_intersection.end(),
				          right_intersection.begin(), right_intersection.end(), std::back_inserter(intersection));
				intersections.emplace(edge, 1, intersection, parent);
			}
		}

		void set_dim(uint8_t _target_dim) {
			if(target_dim != _target_dim) {
				// we're doing a new thing, time to reset our iterators
				edge_it = edges.begin();
				next_edge();
			}
			target_dim = _target_dim;
		}

		bool has_next() {
		restart_search_for_next_simplex:;
			while (intersections.size() < target_dim-1) {
				if (intersections.empty()) {
					next_edge();
					if (intersections.empty())
						return false; // edge enumerator exhausted, so we are done
				} else if (intersections.top().has_next()) {
					std::pair<diameter_entry_t,index_t> nextentry = intersections.top().next();
					diameter_entry_t nextsimplex = nextentry.first;
					index_t nextvertex = nextentry.second;
					std::vector<index_t> new_neighbors, intersection;
					parent.neighborhood(get_diameter(intersections.top().simplex), nextvertex,std::back_inserter(new_neighbors));
					std::sort(new_neighbors.begin(), new_neighbors.end());
					std::set_intersection(intersections.top().neighbors.begin(), intersections.top().neighbors.end(),
					          new_neighbors.begin(), new_neighbors.end(),
					          std::back_inserter(intersection));
					if(!intersection.empty())
						intersections.emplace(nextsimplex, intersections.top().dim+1, intersection, parent);
				} else {
					intersections.pop(); // top enumerator is done, remove so we can set up the next one
				}
			}
			if (intersections.top().has_next())
				return true;
			else {
				// top enumerator does not have a next entry, remove and restart
				intersections.pop();
				goto restart_search_for_next_simplex; // somehow we have found the end of the top
				                                      // enumerator without catching it above;
				                                      // redo.
			}
		}

		diameter_entry_t next() {
			assert(intersections.size() == target_dim-1);
			return intersections.top().next().first;
		}
	};
#endif

	// Original implementation of get zero pivot facet
	diameter_entry_t get_zero_pivot_facet(const diameter_entry_t simplex, const index_t dim) {
		static simplex_boundary_enumerator facets(0, *this);
		facets.set_simplex(simplex, dim);
		while (facets.has_next()) {
			diameter_entry_t facet = facets.next();
			if (get_diameter(facet) == get_diameter(simplex)) return facet;
		}
		return diameter_entry_t(-1);
	}

	//New Implementation of get_zero_pivot_facet based on Theorem 4
	diameter_entry_t get_zero_pivot_facet_theorem4(const diameter_entry_t simplex, const index_t dim) {
#ifndef INORDER
    return get_zero_pivot_facet(simplex, dim);
#else
    if (dim <= 1) return get_zero_pivot_facet(simplex, dim);

    std::vector<index_t> vertices(dim + 1);
    get_simplex_vertices(get_index(simplex), dim, n, vertices.rbegin());
	
	//Get the longedge otherwise compute it
    index_t longedge_index = get_longedge(simplex);
    if (longedge_index == -1) {
        longedge_index = compute_longedge(vertices, get_diameter(simplex));
    }

	//Store vertices of longedge 
    std::vector<index_t> longedge_vertices(2);
    get_simplex_vertices(longedge_index, 1, n, longedge_vertices.rbegin());

    const index_t a = longedge_vertices[0];
    const index_t b = longedge_vertices[1];

    // Theorem 4:
    // delete v_k where k in {0,1,2} is the minimum index not in the diametral edge.
    index_t delete_pos = -1;

	//Find the biggest vertex you can delete.
	for (index_t offset = 0; offset <= dim; ++offset) {
    	index_t p = dim - offset;

    	if (vertices[p] != a && vertices[p] != b) {
        	delete_pos = p;
        	break;
		}
	}
    if (delete_pos == -1) return diameter_entry_t(-1);

	//Calculate index of facet
    index_t facet_index = 0;
    index_t facet_pos = 0;

    for (index_t p = 0; p <= dim; ++p) {
        if (p == delete_pos) continue;

        facet_index += binomial_coeff(vertices[p], facet_pos + 1);
        ++facet_pos;
    }

    coefficient_t facet_coefficient =
        ((delete_pos & 1) ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
	
	//Return zero pivot facet 
    return diameter_entry_t(
        get_diameter(simplex),
        facet_index,
        facet_coefficient,
        longedge_index
    );
#endif
}

	diameter_entry_t get_zero_pivot_cofacet(const diameter_entry_t simplex, const index_t dim) {
#ifdef INORDER
		static simplex_top_coboundary_enumerator cofacets(*this);
#else
		static simplex_coboundary_enumerator cofacets(*this);
#endif
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) == get_diameter(simplex)) return cofacet;
		}
		return diameter_entry_t(-1);
	}

	//New Implementation of get_zero_pivot_cofacet based on Theorem 5 in the paper
	diameter_entry_t get_zero_pivot_cofacet_theorem5_candidate(const diameter_entry_t simplex, const index_t dim) {
#ifndef INORDER
    return get_zero_pivot_cofacet(simplex, dim);
#else
    if (dim < 2) return get_zero_pivot_cofacet(simplex, dim);

    const value_t alpha = get_diameter(simplex);

    std::vector<index_t> vertices(dim + 1);
    get_simplex_vertices(get_index(simplex), dim, n, vertices.rbegin());

    index_t longedge_index = get_longedge(simplex);
    if (longedge_index == -1) {
        longedge_index = compute_longedge(vertices, alpha);
    }

    // Theorem 5:
    // Search through vertices > the second to last largest vertex 
    const index_t cutoff = vertices[dim - 2];

    for (index_t u = n - 1; u > cutoff; --u) {
        bool already_in_simplex = false;

        for (index_t p = 0; p <= dim; ++p) {
            if (vertices[p] == u) {
                already_in_simplex = true;
                break;
            }
        }

        if (already_in_simplex) continue;

		//Check new candidate vertex is within alpha of current vertices
        bool close_to_all = true;

        for (index_t p = 0; p <= dim; ++p) {
            if (dist(u, vertices[p]) > alpha) {
                close_to_all = false;
                break;
            }
        }

        if (!close_to_all) continue;

        std::vector<index_t> cofacet_vertices;
        cofacet_vertices.reserve(dim + 2);

        index_t insert_pos = -1;
        bool inserted = false;

        for (index_t p = 0; p <= dim; ++p) {
            if (!inserted && u < vertices[p]) {
                insert_pos = cofacet_vertices.size();
                cofacet_vertices.push_back(u);
                inserted = true;
            }

            cofacet_vertices.push_back(vertices[p]);
        }

        if (!inserted) {
            insert_pos = cofacet_vertices.size();
            cofacet_vertices.push_back(u);
        }

        index_t cofacet_index = 0;

        for (index_t p = 0; p < static_cast<index_t>(cofacet_vertices.size()); ++p) {
            cofacet_index += binomial_coeff(cofacet_vertices[p], p + 1);
        }

        coefficient_t cofacet_coefficient =
            ((insert_pos & 1) ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;

		//Return cofacet 
        return diameter_entry_t(
            alpha,
            cofacet_index,
            cofacet_coefficient,
            longedge_index
        );
    }

    return diameter_entry_t(-1);
#endif
}

	diameter_entry_t get_zero_apparent_facet(const diameter_entry_t simplex, const index_t dim) {
#if AP_METHOD == 3 || AP_METHOD == 4 || AP_METHOD == 5
    diameter_entry_t facet = get_zero_pivot_facet_theorem4(simplex, dim);
#else
    diameter_entry_t facet = get_zero_pivot_facet(simplex, dim);
#endif

    if (get_index(facet) == -1) return diameter_entry_t(-1);

#if AP_METHOD == 4
    diameter_entry_t cofacet = get_zero_pivot_cofacet_theorem5_candidate(facet, dim - 1);
#elif AP_METHOD == 5
    diameter_entry_t cofacet = get_zero_pivot_cofacet_theorem5_intersection(facet, dim - 1);
#else
    diameter_entry_t cofacet = get_zero_pivot_cofacet(facet, dim - 1);
#endif

    return (get_index(cofacet) == get_index(simplex))
        ? facet
        : diameter_entry_t(-1);
}

	diameter_entry_t get_zero_pivot_cofacet_theorem5_intersection(const diameter_entry_t simplex, const index_t dim) {
#ifndef INORDER
    return get_zero_pivot_cofacet(simplex, dim);
#else
    if (dim < 2) return get_zero_pivot_cofacet(simplex, dim);

    const value_t alpha = get_diameter(simplex);

    std::vector<index_t> vertices(dim + 1);
    get_simplex_vertices(get_index(simplex), dim, n, vertices.rbegin());

    index_t longedge_index = get_longedge(simplex);
    if (longedge_index == -1) {
        longedge_index = compute_longedge(vertices, alpha);
    }

    // Theorem 5 intersection method...
    const index_t cutoff = vertices[dim - 2];

    // Build candidate set by intersecting closed alpha-neighborhoods
    std::vector<index_t> candidates;

    for (index_t u = n - 1; u > cutoff; --u) {
        bool already_in_simplex = false;

        for (index_t p = 0; p <= dim; ++p) {
            if (vertices[p] == u) {
                already_in_simplex = true;
                break;
            }
        }

        if (already_in_simplex) continue;

        if (dist(u, vertices[0]) <= alpha) {
            candidates.push_back(u);
        }
    }

    for (index_t i = 1; i <= dim; ++i) {
        std::vector<index_t> next_candidates;
        next_candidates.reserve(candidates.size());

        for (index_t u : candidates) {
            if (dist(u, vertices[i]) <= alpha) {
                next_candidates.push_back(u);
            }
        }

        candidates.swap(next_candidates);

        if (candidates.empty()) {
            return diameter_entry_t(-1);
        }
    }

    // candidates are in descending order because we scanned from n - 1 downward
    // The first remaining candidate is therefore the greatest valid u
    const index_t u = candidates[0];

    std::vector<index_t> cofacet_vertices;
    cofacet_vertices.reserve(dim + 2);

    index_t insert_pos = -1;
    bool inserted = false;

    for (index_t p = 0; p <= dim; ++p) {
        if (!inserted && u < vertices[p]) {
            insert_pos = cofacet_vertices.size();
            cofacet_vertices.push_back(u);
            inserted = true;
        }

        cofacet_vertices.push_back(vertices[p]);
    }

    if (!inserted) {
        insert_pos = cofacet_vertices.size();
        cofacet_vertices.push_back(u);
    }

    index_t cofacet_index = 0;

    for (index_t p = 0; p < static_cast<index_t>(cofacet_vertices.size()); ++p) {
        cofacet_index += binomial_coeff(cofacet_vertices[p], p + 1);
    }

    coefficient_t cofacet_coefficient =
        ((insert_pos & 1) ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;

    return diameter_entry_t(
        alpha,
        cofacet_index,
        cofacet_coefficient,
        longedge_index
    );
#endif
}

	diameter_entry_t get_zero_apparent_cofacet(const diameter_entry_t simplex, const index_t dim) {
#if AP_METHOD == 0 || AP_METHOD == 3
    diameter_entry_t cofacet = get_zero_pivot_cofacet(simplex, dim);
#elif AP_METHOD == 1 || AP_METHOD == 4
    diameter_entry_t cofacet = get_zero_pivot_cofacet_theorem5_candidate(simplex, dim);
#elif AP_METHOD == 2 || AP_METHOD == 5
    diameter_entry_t cofacet = get_zero_pivot_cofacet_theorem5_intersection(simplex, dim);
#else
#error "Unknown AP_METHOD"
#endif

    if (get_index(cofacet) == -1) return diameter_entry_t(-1);

#if AP_METHOD == 4 || AP_METHOD == 5
    diameter_entry_t facet = get_zero_pivot_facet_theorem4(cofacet, dim + 1);
#else
    diameter_entry_t facet = get_zero_pivot_facet(cofacet, dim + 1);
#endif

    return (get_index(facet) == get_index(simplex))
        ? cofacet
        : diameter_entry_t(-1);
}

	bool is_in_zero_apparent_pair(const diameter_entry_t simplex, const index_t dim) {
		return (get_index(get_zero_apparent_cofacet(simplex, dim)) != -1) ||
		       (get_index(get_zero_apparent_facet(simplex, dim)) != -1);
	}

	void assemble_columns_to_reduce(std::vector<diameter_index_t>& simplices,
	                                std::vector<diameter_index_t>& columns_to_reduce,
	                                entry_hash_map& pivot_column_index, index_t dim) {

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << "assembling columns" << std::flush;
		std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now() + time_step;
#endif

		columns_to_reduce.clear();
		std::vector<diameter_index_t> next_simplices;

#ifdef INORDER
		//static simplex_top_coboundary_enumerator topcofacets(*this);
		static recursive_top_simplex_enumerator topcofacets(*this);
		topcofacets.set_dim(dim);
		while(topcofacets.has_next()) {
			auto cofacet = topcofacets.next();
			if (!is_in_zero_apparent_pair(cofacet, dim) &&
			    (pivot_column_index.find(get_entry(cofacet)) == pivot_column_index.end()))
				columns_to_reduce.push_back({get_diameter(cofacet), get_index(cofacet), get_longedge(cofacet)});
		}
#else
		static simplex_coboundary_enumerator cofacets(*this);

		for (diameter_index_t& simplex : simplices) {
			cofacets.set_simplex(diameter_entry_t(simplex, 1), dim - 1);

			while (cofacets.has_next(false)) {
#ifdef INDICATE_PROGRESS
				if (std::chrono::steady_clock::now() > next) {
					std::cerr << clear_line << "assembling " << next_simplices.size()
					          << " columns (processing " << std::distance(&simplices[0], &simplex)
					          << "/" << simplices.size() << " simplices)" << std::flush;
					next = std::chrono::steady_clock::now() + time_step;
				}
#endif
				auto cofacet = cofacets.next();
				if (get_diameter(cofacet) <= threshold) {
					if (dim < dim_max)
						next_simplices.push_back({get_diameter(cofacet), get_index(cofacet)});
					if (!is_in_zero_apparent_pair(cofacet, dim) &&
					    (pivot_column_index.find(get_entry(cofacet)) == pivot_column_index.end()))
						columns_to_reduce.push_back({get_diameter(cofacet), get_index(cofacet)});
				}
			}
		}
		if (dim < dim_max) simplices.swap(next_simplices);

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << "sorting " << columns_to_reduce.size() << " columns"
		          << std::flush;
#endif

		std::sort(columns_to_reduce.begin(), columns_to_reduce.end(),
		          greater_diameter_or_smaller_index<diameter_index_t>);
#endif // INORDER
#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << std::flush;
#endif
	}

	void compute_dim_0_pairs(std::vector<diameter_index_t>& edges,
	                         std::vector<diameter_index_t>& columns_to_reduce) {
#ifdef PRINT_PERSISTENCE_PAIRS
		std::cout << "persistence intervals in dim 0:" << std::endl;
#endif

		union_find dset(n);

		edges = get_edges();
		std::sort(edges.rbegin(), edges.rend(),
		          greater_diameter_or_smaller_index<diameter_index_t>);
		std::vector<index_t> vertices_of_edge(2);
		for (auto e : edges) {
			get_simplex_vertices(get_index(e), 1, n, vertices_of_edge.rbegin());
			index_t u = dset.find(vertices_of_edge[0]), v = dset.find(vertices_of_edge[1]);

			if (u != v) {
#ifdef PRINT_PERSISTENCE_PAIRS
				if (get_diameter(e) != 0)
					std::cout << " [0," << get_diameter(e) << ")" << std::endl;
#endif
				dset.link(u, v);
			} else if ((dim_max > 0) && (get_index(get_zero_apparent_cofacet(e, 1)) == -1))
				columns_to_reduce.push_back(e);
		}
		if (dim_max > 0) std::reverse(columns_to_reduce.begin(), columns_to_reduce.end());

#ifdef PRINT_PERSISTENCE_PAIRS
		for (index_t i = 0; i < n; ++i)
			if (dset.find(i) == i) std::cout << " [0, )" << std::endl;
#endif
	}

	template <typename Column> diameter_entry_t pop_pivot(Column& column) {
		diameter_entry_t pivot(-1);
#ifdef USE_COEFFICIENTS
		while (!column.empty()) {
			if (get_coefficient(pivot) == 0)
				pivot = column.top();
			else if (get_index(column.top()) != get_index(pivot))
				return pivot;
			else
				set_coefficient(pivot,
				                (get_coefficient(pivot) + get_coefficient(column.top())) % modulus);
			column.pop();
		}
		return (get_coefficient(pivot) == 0) ? -1 : pivot;
#else
		while (!column.empty()) {
			pivot = column.top();
			column.pop();
			if (column.empty() || get_index(column.top()) != get_index(pivot)) return pivot;
			column.pop();
		}
		return -1;
#endif
	}

	template <typename Column> diameter_entry_t get_pivot(Column& column) {
		diameter_entry_t result = pop_pivot(column);
		if (get_index(result) != -1) column.push(result);
		return result;
	}

	template <typename Column>
	diameter_entry_t init_coboundary_and_get_pivot(const diameter_entry_t simplex,
	                                               Column& working_coboundary, const index_t& dim,
	                                               entry_hash_map& pivot_column_index) {
		static simplex_coboundary_enumerator cofacets(*this);
		bool check_for_emergent_pair = true;
		cofacet_entries.clear();
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) <= threshold) {
				cofacet_entries.push_back(cofacet);
				if (check_for_emergent_pair && (get_diameter(simplex) == get_diameter(cofacet))) {
					if ((pivot_column_index.find(get_entry(cofacet)) == pivot_column_index.end()) &&
					    (get_index(get_zero_apparent_facet(cofacet, dim + 1)) == -1))
						return cofacet;
					check_for_emergent_pair = false;
				}
			}
		}
		for (auto cofacet : cofacet_entries) working_coboundary.push(cofacet);

		return get_pivot(working_coboundary);
	}

	template <typename Column>
	void add_simplex_coboundary(const diameter_entry_t simplex, const index_t& dim,
	                            Column& working_reduction_column, Column& working_coboundary) {
		static simplex_coboundary_enumerator cofacets(*this);
		working_reduction_column.push(simplex);
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) <= threshold) working_coboundary.push(cofacet);
		}
	}

	template <typename Column>
	void add_coboundary(compressed_sparse_matrix<diameter_entry_t>& reduction_matrix,
	                    const std::vector<diameter_index_t>& columns_to_reduce,
	                    const size_t index_column_to_add, const coefficient_t factor,
	                    const size_t& dim, Column& working_reduction_column,
	                    Column& working_coboundary) {
		diameter_entry_t column_to_add(columns_to_reduce[index_column_to_add], factor);
		add_simplex_coboundary(column_to_add, dim, working_reduction_column, working_coboundary);

		for (diameter_entry_t simplex : reduction_matrix.subrange(index_column_to_add)) {
			set_coefficient(simplex, get_coefficient(simplex) * factor % modulus);
			add_simplex_coboundary(simplex, dim, working_reduction_column, working_coboundary);
		}
	}

	void compute_pairs(const std::vector<diameter_index_t>& columns_to_reduce,
	                   entry_hash_map& pivot_column_index, const index_t dim) {

#ifdef PRINT_PERSISTENCE_PAIRS
		std::cout << "persistence intervals in dim " << dim << ":" << std::endl;
#endif

		compressed_sparse_matrix<diameter_entry_t> reduction_matrix;
		
#ifdef INDICATE_PROGRESS
		std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now() + time_step;
#endif
		for (size_t index_column_to_reduce = 0; index_column_to_reduce < columns_to_reduce.size();
		     ++index_column_to_reduce) {

			diameter_entry_t column_to_reduce(columns_to_reduce[index_column_to_reduce], 1);
			value_t diameter = get_diameter(column_to_reduce);

			reduction_matrix.append_column();

			std::priority_queue<diameter_entry_t, std::vector<diameter_entry_t>,
			                    greater_diameter_or_smaller_index_comp<diameter_entry_t>>
			    working_reduction_column, working_coboundary;

			diameter_entry_t e, pivot = init_coboundary_and_get_pivot(
			                        column_to_reduce, working_coboundary, dim, pivot_column_index);

			while (true) {
#ifdef INDICATE_PROGRESS
				if (std::chrono::steady_clock::now() > next) {
					std::cerr << clear_line << "reducing column " << index_column_to_reduce + 1
					          << "/" << columns_to_reduce.size() << " (diameter " << diameter << ")"
					          << std::flush;
					next = std::chrono::steady_clock::now() + time_step;
				}
#endif
				if (get_index(pivot) != -1) {
					auto pair = pivot_column_index.find(get_entry(pivot));
					if (pair != pivot_column_index.end()) {
						entry_t other_pivot = pair->first;
						index_t index_column_to_add = pair->second;
						coefficient_t factor =
						    modulus - get_coefficient(pivot) *
						                  multiplicative_inverse[get_coefficient(other_pivot)] %
						                  modulus;

						add_coboundary(reduction_matrix, columns_to_reduce, index_column_to_add,
						               factor, dim, working_reduction_column, working_coboundary);

						pivot = get_pivot(working_coboundary);
					} else if (get_index(e = get_zero_apparent_facet(pivot, dim + 1)) != -1) {
						set_coefficient(e, modulus - get_coefficient(e));

						add_simplex_coboundary(e, dim, working_reduction_column, working_coboundary);

						pivot = get_pivot(working_coboundary);
					} else {
#ifdef PRINT_PERSISTENCE_PAIRS
						value_t death = get_diameter(pivot);
						if (death > diameter * ratio) {
#ifdef INDICATE_PROGRESS
							std::cerr << clear_line << std::flush;
#endif
							std::cout << " [" << diameter << "," << death << ")" << std::endl;
						}
#endif
						pivot_column_index.insert({get_entry(pivot), index_column_to_reduce});

						while (true) {
							diameter_entry_t e = pop_pivot(working_reduction_column);
							if (get_index(e) == -1) break;
							assert(get_coefficient(e) > 0);
							reduction_matrix.push_back(e);
						}
						break;
					}
				} else {
#ifdef PRINT_PERSISTENCE_PAIRS
#ifdef INDICATE_PROGRESS
					std::cerr << clear_line << std::flush;
#endif
					std::cout << " [" << diameter << ", )" << std::endl;
#endif
					break;
				}
			}
		}
#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << std::flush;
#endif
	}

	std::vector<diameter_index_t> get_edges();

	void compute_barcodes() {
		std::vector<diameter_index_t> simplices, columns_to_reduce;

		compute_dim_0_pairs(simplices, columns_to_reduce);

		for (index_t dim = 1; dim <= dim_max; ++dim) {
			entry_hash_map pivot_column_index;
			pivot_column_index.reserve(columns_to_reduce.size());

			compute_pairs(columns_to_reduce, pivot_column_index, dim);

			if (dim < dim_max)
				assemble_columns_to_reduce(simplices, columns_to_reduce, pivot_column_index,
				                           dim + 1);
		}
	}
};

#ifdef INORDER
template<>
template<class Out>
const Out ripser<sparse_distance_matrix>::neighborhood(
    value_t threshold, index_t vertex, Out out) const {
	for(auto& entry : this->dist.sorted_neighbors[vertex]) {
		if(get_diameter(entry) < threshold)
			*out++ = get_index(entry);
		else
			break;
	}
	return out;
}

template<>
class ripser<sparse_distance_matrix>::simplex_top_coboundary_enumerator {
	index_t idx_below, idx_above, k;
	std::vector<index_t> vertices;
	std::vector<index_t> longedge;
	std::vector<value_t> distances;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator > neighbor_it;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_end;
	index_t lastindex;
	diameter_entry_t simplex;
	index_diameter_t neighbor;
	index_t dim;
	const coefficient_t modulus;
	const binomial_coeff_table& binomial_coeff;
	const ripser& parent;

public:
	simplex_top_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
	                                  const ripser& _parent)
	    : dim(_dim), modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
	      parent(_parent) {
		set_simplex(_simplex, _dim);
	}

	simplex_top_coboundary_enumerator(const ripser& _parent)
	    : modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
	      parent(_parent) {}

	void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
		idx_below = get_index(_simplex);
		idx_above = 0;
		dim = _dim;
		k = dim + 1;
		simplex = _simplex;
		vertices.resize(dim + 1);
		neighbor_it.resize(dim+1);
		neighbor_end.resize(dim+1);
		distances.resize(dim + 1);
		longedge.resize(2);
		parent.get_simplex_vertices(get_index(_simplex), dim, parent.n, vertices.rbegin());
		if(get_longedge(simplex) == -1) {
			parent.get_simplex_vertices(parent.compute_longedge(vertices, get_diameter(simplex)), 1, parent.n, longedge.rbegin());
		} else {
			parent.get_simplex_vertices(get_longedge(simplex), 1, parent.n, longedge.rbegin());
		}
		for(int i=0; i < dim+1; i++) {
			neighbor_it[i] = parent.dist.neighbors[vertices[i]].rbegin();
			neighbor_end[i] = parent.dist.neighbors[vertices[i]].rend();
		}
		lastindex = vertices[dim];
		if ((dim >= 1) && (longedge[1] == vertices[dim])) lastindex = vertices[dim - 1];
		if ((dim >= 1) && (longedge[1] == vertices[dim]) && (longedge[0] == vertices[dim - 1])) {
			if (dim >= 2)
				lastindex = vertices[dim - 2];
			else
				lastindex = -1;
		}
	}

	bool is_valid() {
		for(index_t i = 0; i < neighbor_it.size(); i++) {
			if(neighbor_it[i] == neighbor_end[i])
				return false;
		}
		index_t j = get_index(neighbor);
		if(j < 0) return false;
		if(j < lastindex) return false;
		if(dim < 1) return true;
		for (index_t i = 0; i < dim + 1; i++) {
			if(j == get_index(vertices[i])) return false;
			distances[i] = get_diameter(*neighbor_it[i]);
			if(distances[i] > get_diameter(simplex)) return false;
		}
		if (j > vertices[dim]) {
			return std::all_of(distances.begin(), distances.end(),
							   [this](value_t d) { return d <= get_diameter(simplex); }); // case 1
		} else if ((vertices[dim] > j) && (j > vertices[dim-1])) {
			return (distances[dim] <= get_diameter(simplex)) &&
				   std::all_of(distances.begin(), --distances.end(),
							   [this](value_t d) { return d < get_diameter(simplex); }); // case 2
		} else if ((vertices[dim-1] > j) && (j > lastindex)) {
			return std::all_of(distances.begin(), distances.end(),
							   [this](value_t d) { return d < get_diameter(simplex); }); // case 3
		}
		else
			return false;
	}

	bool step_next() {
		for(auto& it0 = neighbor_it[0]; it0 != neighbor_end[0]; it0++) {
			neighbor = *it0;
			if(get_diameter(neighbor) > get_diameter(simplex))
				continue; // keep going until you find something close enough to v0
			for(auto& v : vertices) {
				if(v == get_index(neighbor))
					goto s_t_c_e_continue_outer_loop;
			}
			for(index_t i = 1; i < neighbor_it.size(); i++) {
				for(auto& it = neighbor_it[i]; it != neighbor_end[i]; it++) {
					if(get_index(*it) <= get_index(neighbor))
						break; // run down the next iterator until it's equal or beyond it0
				}
				if(neighbor_it[i] == neighbor_end[i])
					return false; // hit the end of an iterator, bail out
				if(get_index(*neighbor_it[i]) < get_index(neighbor)) {
					goto s_t_c_e_continue_outer_loop; // if any of the other iterators overshot, step down it0
				}
			}
			// if we get here, all iterators point to the same vertex, and this vertex is close
			// enough to all the others
			// adjust k, idx_above and idx_below, then return true
			while (k > 0 && vertices[k - 1] > get_index(neighbor)) {
				idx_below -= binomial_coeff(vertices[k - 1], k);
				idx_above += binomial_coeff(vertices[k - 1], k + 1);
				--k;
			}
			return true;
			s_t_c_e_continue_outer_loop:;
		}
		return false;
	}

	bool has_next() {
		while(step_next() && !is_valid()) {
			neighbor_it[0]++; // if is_valid fails, move on from this candidate
		}
		return is_valid();
	}

	diameter_entry_t next() {
		neighbor_it[0]++;
		value_t cofacet_diameter = std::max(get_diameter(simplex), get_diameter(neighbor));
		index_t longedge = get_longedge(simplex);
		if(longedge == -1)
			longedge = parent.compute_longedge(vertices, get_diameter(simplex));
		index_t cofacet_index = idx_above + binomial_coeff(get_index(neighbor), k + 1) + idx_below;
		coefficient_t cofacet_coefficient =
		    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient, longedge);
	}
};
#endif


template <> class ripser<compressed_lower_distance_matrix>::simplex_coboundary_enumerator {
	index_t idx_below, idx_above, j, k;
	std::vector<index_t> vertices;
	diameter_entry_t simplex;
	const coefficient_t modulus;
	const compressed_lower_distance_matrix& dist;
	const binomial_coeff_table& binomial_coeff;
	const ripser& parent;

public:
	simplex_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
	                              const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	      binomial_coeff(_parent.binomial_coeff), parent(_parent) {
		if (get_index(_simplex) != -1)
			parent.get_simplex_vertices(get_index(_simplex), _dim, parent.n, vertices.rbegin());
	}

	simplex_coboundary_enumerator(const ripser& _parent) : modulus(_parent.modulus), dist(_parent.dist),
	binomial_coeff(_parent.binomial_coeff), parent(_parent) {}

	void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
		idx_below = get_index(_simplex);
		idx_above = 0;
		j = parent.n - 1;
		k = _dim + 1;
		simplex = _simplex;
		vertices.resize(_dim + 1);
		parent.get_simplex_vertices(get_index(_simplex), _dim, parent.n, vertices.rbegin());
	}

	bool has_next(bool all_cofacets = true) {
		return (j >= k && (all_cofacets || binomial_coeff(j, k) > idx_below));
	}

	diameter_entry_t next() {
		while ((binomial_coeff(j, k) <= idx_below)) {
			idx_below -= binomial_coeff(j, k);
			idx_above += binomial_coeff(j, k + 1);
			--j;
			--k;
			assert(k != -1);
		}
		value_t cofacet_diameter = get_diameter(simplex);
#ifdef INORDER
	    index_t longedge = get_longedge(simplex);
#endif
		for (index_t i : vertices) {
#ifdef INORDER
			if(cofacet_diameter < dist(j, i)) {
				cofacet_diameter = dist(j, i);
				longedge = parent.get_edge_index(std::max(j,i), std::min(j,i));
			} else if(cofacet_diameter == dist(j,i)) {
				longedge = std::min(longedge, parent.get_edge_index(std::max(j,i), std::min(j,i)));
			}
#else
			cofacet_diameter = std::max(cofacet_diameter, dist(j, i));
#endif
		}
		index_t cofacet_index = idx_above + binomial_coeff(j--, k + 1) + idx_below;
		coefficient_t cofacet_coefficient =
		    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
#ifdef INORDER
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient, longedge);
#else
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient);
#endif
	}
};

template <> class ripser<sparse_distance_matrix>::simplex_coboundary_enumerator {
	index_t idx_below, idx_above, k;
	std::vector<index_t> vertices;
	diameter_entry_t simplex;
	const coefficient_t modulus;
	const sparse_distance_matrix& dist;
	const binomial_coeff_table& binomial_coeff;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_it;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_end;
	index_diameter_t neighbor;
#ifdef INORDER
	index_t neighbor_vertex;
#endif
	const ripser& parent;

public:
	simplex_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
	                              const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	      binomial_coeff(_parent.binomial_coeff), parent(_parent) {
		if (get_index(_simplex) != -1) set_simplex(_simplex, _dim);
	}

	simplex_coboundary_enumerator(const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	binomial_coeff(_parent.binomial_coeff), parent(_parent) {}

	void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
		idx_below = get_index(_simplex);
		idx_above = 0;
		k = _dim + 1;
		simplex = _simplex;
		vertices.resize(_dim + 1);
		parent.get_simplex_vertices(idx_below, _dim, parent.n, vertices.rbegin());

		neighbor_it.resize(_dim + 1);
		neighbor_end.resize(_dim + 1);
		for (index_t i = 0; i <= _dim; ++i) {
			auto v = vertices[i];
			neighbor_it[i] = dist.neighbors[v].rbegin();
			neighbor_end[i] = dist.neighbors[v].rend();
		}
	}

	bool has_next(bool all_cofacets = true) {
		for (auto &it0 = neighbor_it[0], &end0 = neighbor_end[0]; it0 != end0; ++it0) {
			neighbor = *it0;
#ifdef INORDER
			neighbor_vertex = vertices[0];
#endif
			for (size_t idx = 1; idx < neighbor_it.size(); ++idx) {
				auto &it = neighbor_it[idx], end = neighbor_end[idx];
				while (get_index(*it) > get_index(neighbor))
					if (++it == end) return false;
				if (get_index(*it) != get_index(neighbor))
					goto continue_outer;
				else {
#ifdef INORDER
					if(neighbor < *it) {
						neighbor = *it;
						neighbor_vertex = vertices[idx];
					}
#else
					neighbor = std::max(neighbor, *it);
#endif
				}
			}
			while (k > 0 && vertices[k - 1] > get_index(neighbor)) {
				if (!all_cofacets) return false;
				idx_below -= binomial_coeff(vertices[k - 1], k);
				idx_above += binomial_coeff(vertices[k - 1], k + 1);
				--k;
			}
			return true;
		continue_outer:;
		}
		return false;
	}

	diameter_entry_t next() {
		++neighbor_it[0];
		value_t cofacet_diameter = std::max(get_diameter(simplex), get_diameter(neighbor));
#ifdef INORDER
		index_t longedge = get_longedge(simplex);
		if(get_diameter(neighbor) > get_diameter(simplex)) {
			longedge = parent.get_edge_index(std::max(get_index(neighbor),get_index(neighbor_vertex)), std::min(get_index(neighbor), get_index(neighbor_vertex)));
		} else if (get_diameter(neighbor) == get_diameter(simplex)) {
			longedge = std::min(longedge,
				parent.get_edge_index(std::max(get_index(neighbor),get_index(neighbor_vertex)), std::min(get_index(neighbor), get_index(neighbor_vertex))));
		}
#endif
		index_t cofacet_index = idx_above + binomial_coeff(get_index(neighbor), k + 1) + idx_below;
		coefficient_t cofacet_coefficient =
		    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
#ifdef INORDER
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient, longedge);
#else
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient);
#endif
	}
};

template <> std::vector<diameter_index_t> ripser<compressed_lower_distance_matrix>::get_edges() {
	std::vector<diameter_index_t> edges;
	std::vector<index_t> vertices(2);
	for (index_t index = binomial_coeff(n, 2); index-- > 0;) {
		get_simplex_vertices(index, 1, dist.size(), vertices.rbegin());
		value_t length = dist(vertices[0], vertices[1]);
		if (length <= threshold)
#ifdef INORDER
			edges.push_back({length, index, index});
#else
			edges.push_back({length, index});
#endif
	}
	return edges;
}

template <> std::vector<diameter_index_t> ripser<sparse_distance_matrix>::get_edges() {
	std::vector<diameter_index_t> edges;
	for (index_t i = 0; i < n; ++i)
		for (auto n : dist.neighbors[i]) {
			index_t j = get_index(n);
			if (i > j)
#ifdef INORDER
				edges.push_back({get_diameter(n), get_edge_index(i, j), get_edge_index(i, j)});
#else
				edges.push_back({get_diameter(n), get_edge_index(i, j)});
#endif
		}
	return edges;
}

enum file_format {
	LOWER_DISTANCE_MATRIX,
	UPPER_DISTANCE_MATRIX,
	DISTANCE_MATRIX,
	POINT_CLOUD,
	DIPHA,
	SPARSE,
	BINARY
};

static const uint16_t endian_check(0xff00);
static const bool is_big_endian = *reinterpret_cast<const uint8_t*>(&endian_check);

template <typename T> T read(std::istream& input_stream) {
	T result;
	char* p = reinterpret_cast<char*>(&result);
	if (input_stream.read(p, sizeof(T)).gcount() != sizeof(T)) return T();
	if (is_big_endian) std::reverse(p, p + sizeof(T));
	return result;
}

euclidean_distance_matrix read_point_cloud(std::istream& input_stream) {
	std::vector<std::vector<value_t>> points;

	std::string line;
	value_t value;
	while (std::getline(input_stream, line)) {
		std::vector<value_t> point;
		std::istringstream s(line);
		while (s >> value) {
			point.push_back(value);
			s.ignore();
		}
		if (!point.empty()) points.push_back(point);
		assert(point.size() == points.front().size());
	}

	euclidean_distance_matrix eucl_dist(std::move(points));
	index_t n = eucl_dist.size();
	std::cout << "point cloud with " << n << " points in dimension "
	          << eucl_dist.points.front().size() << std::endl;

	return eucl_dist;
}

sparse_distance_matrix read_sparse_distance_matrix(std::istream& input_stream) {
	std::vector<std::vector<index_diameter_t>> neighbors;
	index_t num_edges = 0;

	std::string line;
	while (std::getline(input_stream, line)) {
		std::istringstream s(line);
		size_t i, j;
		value_t value;
		s >> i;
		s.ignore();
		s >> j;
		s.ignore();
		s >> value;
		s.ignore();
		if (i != j) {
			neighbors.resize(std::max({neighbors.size(), i + 1, j + 1}));
#ifdef INORDER
			neighbors[i].push_back({j, value, -1});
			neighbors[j].push_back({i, value, -1});
#else
			neighbors[i].push_back({j, value});
			neighbors[j].push_back({i, value});
#endif
			++num_edges;
		}
	}

	for (size_t i = 0; i < neighbors.size(); ++i)
		std::sort(neighbors[i].begin(), neighbors[i].end());

	return sparse_distance_matrix(std::move(neighbors), num_edges);
}

compressed_lower_distance_matrix read_lower_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;
	value_t value;
	while (input_stream >> value) {
		distances.push_back(value);
		input_stream.ignore();
	}

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_upper_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;
	value_t value;
	while (input_stream >> value) {
		distances.push_back(value);
		input_stream.ignore();
	}

	return compressed_lower_distance_matrix(compressed_upper_distance_matrix(std::move(distances)));
}

compressed_lower_distance_matrix read_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;

	std::string line;
	value_t value;
	for (int i = 0; std::getline(input_stream, line); ++i) {
		std::istringstream s(line);
		for (int j = 0; j < i && s >> value; ++j) {
			distances.push_back(value);
			s.ignore();
		}
	}

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_dipha(std::istream& input_stream) {
	if (read<int64_t>(input_stream) != 8067171840) {
		std::cerr << "input is not a Dipha file (magic number: 8067171840)" << std::endl;
		exit(-1);
	}

	if (read<int64_t>(input_stream) != 7) {
		std::cerr << "input is not a Dipha distance matrix (file type: 7)" << std::endl;
		exit(-1);
	}

	index_t n = read<int64_t>(input_stream);

	std::vector<value_t> distances;

	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			if (i > j)
				distances.push_back(read<double>(input_stream));
			else
				read<double>(input_stream);

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_binary(std::istream& input_stream) {
	std::vector<value_t> distances;
	while (!input_stream.eof()) distances.push_back(read<value_t>(input_stream));
	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_file(std::istream& input_stream, const file_format format) {
	switch (format) {
	case LOWER_DISTANCE_MATRIX:
		return read_lower_distance_matrix(input_stream);
	case UPPER_DISTANCE_MATRIX:
		return read_upper_distance_matrix(input_stream);
	case DISTANCE_MATRIX:
		return read_distance_matrix(input_stream);
	case POINT_CLOUD:
		return read_point_cloud(input_stream);
	case DIPHA:
		return read_dipha(input_stream);
	default:
		return read_binary(input_stream);
	}
}

void print_usage_and_exit(int exit_code) {
	std::cerr
	    << "Usage: "
	    << "ripser "
	    << "[options] [filename]" << std::endl
	    << std::endl
	    << "Options:" << std::endl
	    << std::endl
	    << "  --help           print this screen" << std::endl
	    << "  --format         use the specified file format for the input. Options are:"
	    << std::endl
	    << "                     lower-distance (lower triangular distance matrix)"
	    << std::endl
	    << "                     upper-distance (upper triangular distance matrix)" << std::endl
	    << "         (default:)  distance       (distance matrix; only lower triangular part is read)" << std::endl
	    << "                     point-cloud    (point cloud in Euclidean space)" << std::endl
	    << "                     dipha          (distance matrix in DIPHA file format)" << std::endl
	    << "                     sparse         (sparse distance matrix in sparse triplet format)"
	    << std::endl
	    << "                     binary         (lower triangular distance matrix in binary format)"
	    << std::endl
	    << "  --dim <k>        compute persistent homology up to dimension k" << std::endl
	    << "  --threshold <t>  compute Rips complexes up to diameter t" << std::endl
#ifdef USE_COEFFICIENTS
	    << "  --modulus <p>    compute homology with coefficients in the prime field Z/pZ"
	    << std::endl
#endif
	    << "  --ratio <r>      only show persistence pairs with death/birth ratio > r" << std::endl
	    << std::endl;
	exit(exit_code);
}

int main(int argc, char** argv) {
	const char* filename = nullptr;

	file_format format = DISTANCE_MATRIX;

	index_t dim_max = 1;
	value_t threshold = std::numeric_limits<value_t>::max();
	float ratio = 1;
	coefficient_t modulus = 2;

	for (index_t i = 1; i < argc; ++i) {
		const std::string arg(argv[i]);
		if (arg == "--help") {
			print_usage_and_exit(0);
		} else if (arg == "--dim") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			dim_max = std::stol(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--threshold") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			threshold = std::stof(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--ratio") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			ratio = std::stof(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--format") {
			std::string parameter = std::string(argv[++i]);
			if (parameter.rfind("lower", 0) == 0)
				format = LOWER_DISTANCE_MATRIX;
			else if (parameter.rfind("upper", 0) == 0)
				format = UPPER_DISTANCE_MATRIX;
			else if (parameter.rfind("dist", 0) == 0)
				format = DISTANCE_MATRIX;
			else if (parameter.rfind("point", 0) == 0)
				format = POINT_CLOUD;
			else if (parameter == "dipha")
				format = DIPHA;
			else if (parameter == "sparse")
				format = SPARSE;
			else if (parameter == "binary")
				format = BINARY;
			else
				print_usage_and_exit(-1);
#ifdef USE_COEFFICIENTS
		} else if (arg == "--modulus") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			modulus = std::stol(parameter, &next_pos);
			if (next_pos != parameter.size() || !is_prime(modulus)) print_usage_and_exit(-1);
#endif
		} else {
			if (filename) { print_usage_and_exit(-1); }
			filename = argv[i];
		}
	}

	std::ifstream file_stream(filename);
	if (filename && file_stream.fail()) {
		std::cerr << "couldn't open file " << filename << std::endl;
		exit(-1);
	}

	if (format == SPARSE) {
		sparse_distance_matrix dist =
		    read_sparse_distance_matrix(filename ? file_stream : std::cin);
		std::cout << "sparse distance matrix with " << dist.size() << " points and "
		          << dist.num_edges << "/" << (dist.size() * (dist.size() - 1)) / 2 << " entries"
		          << std::endl;

		ripser<sparse_distance_matrix>(std::move(dist), dim_max, threshold, ratio, modulus)
		    .compute_barcodes();
	} else if (format == POINT_CLOUD && threshold < std::numeric_limits<value_t>::max()) {
		sparse_distance_matrix dist(read_point_cloud(filename ? file_stream : std::cin), threshold);
		ripser<sparse_distance_matrix>(std::move(dist), dim_max, threshold, ratio, modulus)
				.compute_barcodes();
	} else {
		compressed_lower_distance_matrix dist =
		    read_file(filename ? file_stream : std::cin, format);

		value_t min = std::numeric_limits<value_t>::infinity(),
		        max = -std::numeric_limits<value_t>::infinity(), max_finite = max;
		int num_edges = 0;

		value_t enclosing_radius = std::numeric_limits<value_t>::infinity();
		if (threshold == std::numeric_limits<value_t>::max()) {
			for (size_t i = 0; i < dist.size(); ++i) {
				value_t r_i = -std::numeric_limits<value_t>::infinity();
				for (size_t j = 0; j < dist.size(); ++j) r_i = std::max(r_i, dist(i, j));
				enclosing_radius = std::min(enclosing_radius, r_i);
			}
		}

		for (auto d : dist.distances) {
			min = std::min(min, d);
			max = std::max(max, d);
			if (d != std::numeric_limits<value_t>::infinity()) max_finite = std::max(max_finite, d);
			if (d <= threshold) ++num_edges;
		}
		std::cout << "value range: [" << min << "," << max_finite << "]" << std::endl;

		if (threshold == std::numeric_limits<value_t>::max()) {
			std::cout << "distance matrix with " << dist.size()
			          << " points, using threshold at enclosing radius " << enclosing_radius
			          << std::endl;
			ripser<compressed_lower_distance_matrix>(std::move(dist), dim_max, enclosing_radius,
			                                         ratio, modulus)
			    .compute_barcodes();
		} else {
			std::cout << "sparse distance matrix with " << dist.size() << " points and "
			          << num_edges << "/" << (dist.size() * (dist.size() - 1)) / 2 << " entries"
			          << std::endl;

			ripser<sparse_distance_matrix>(sparse_distance_matrix(std::move(dist), threshold),
			                               dim_max, threshold, ratio, modulus)
			    .compute_barcodes();
		}
		exit(0);
	}
}
