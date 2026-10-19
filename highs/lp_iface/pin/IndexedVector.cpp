// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/IndexedVector.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <new>

namespace pinlp {

namespace {
// Portable 64-byte alignment: over-allocate and keep the raw pointer just
// below the aligned block.
double* allocateAligned(size_t n) {
  if (n == 0) return nullptr;
  const size_t bytes = n * sizeof(double) + 64 + sizeof(void*);
  void* raw = std::malloc(bytes);
  if (!raw) throw std::bad_alloc();
  const uintptr_t base = reinterpret_cast<uintptr_t>(raw) + sizeof(void*);
  const uintptr_t aligned = (base + 63) & ~uintptr_t(63);
  reinterpret_cast<void**>(aligned)[-1] = raw;
  return reinterpret_cast<double*>(aligned);
}
void freeAligned(double* p) {
  if (p) std::free(reinterpret_cast<void**>(p)[-1]);
}
}  // namespace

DoubleArray::DoubleArray(const DoubleArray& other) {
  reserve(other.size_);
  size_ = other.size_;
  if (size_) std::memcpy(data_, other.data_, size_ * sizeof(double));
}

DoubleArray& DoubleArray::operator=(const DoubleArray& other) {
  if (this == &other) return *this;
  if (capacity_ < other.size_) {
    freeAligned(data_);
    data_ = nullptr;
    size_ = capacity_ = 0;  // reserve must not copy from the freed buffer
    reserve(other.size_);
  }
  size_ = other.size_;
  if (size_) std::memcpy(data_, other.data_, size_ * sizeof(double));
  return *this;
}

DoubleArray::DoubleArray(DoubleArray&& other) noexcept
    : data_(other.data_), size_(other.size_), capacity_(other.capacity_) {
  other.data_ = nullptr;
  other.size_ = other.capacity_ = 0;
}

DoubleArray& DoubleArray::operator=(DoubleArray&& other) noexcept {
  if (this == &other) return *this;
  freeAligned(data_);
  data_ = other.data_;
  size_ = other.size_;
  capacity_ = other.capacity_;
  other.data_ = nullptr;
  other.size_ = other.capacity_ = 0;
  return *this;
}

DoubleArray::~DoubleArray() { freeAligned(data_); }

void DoubleArray::reserve(size_t n) {
  if (n <= capacity_) return;
  double* p = allocateAligned(n);
  if (size_) std::memcpy(p, data_, size_ * sizeof(double));
  freeAligned(data_);
  data_ = p;
  capacity_ = n;
}

void DoubleArray::resize(size_t n) {
  if (n > capacity_) reserve(std::max(n, capacity_ + capacity_ / 2));
  if (n > size_) std::memset(data_ + size_, 0, (n - size_) * sizeof(double));
  size_ = n;
}

void StampSet::setup(int dim) {
  stamp_.assign(size_t(dim), 0);
  generation_ = 1;
}

void StampSet::wrap() {
  std::fill(stamp_.begin(), stamp_.end(), 0);
  generation_ = 1;
}

void IndexedVector::setup(int dim, double indexedFill) {
  fill_ = indexedFill;
  if (size_t(dim) > val_.size()) {
    val_ = DoubleArray(size_t(dim));
    idx_.assign(size_t(dim), 0);
  } else {
    std::memset(val_.data(), 0, val_.size() * sizeof(double));
  }
  dim_ = dim;
  limit_ = int(fill_ * dim);
  count_ = 0;
  indexed_ = true;
}

void IndexedVector::setDim(int dim) {
  if (size_t(dim) > val_.size()) {
    setup(dim, fill_);
    return;
  }
  dim_ = dim;
  limit_ = int(fill_ * dim);
  count_ = 0;
  indexed_ = true;
}

void IndexedVector::resizeKeep(int dim) {
  if (dim >= dim_) {
    if (size_t(dim) > val_.size()) {
      DoubleArray v{size_t(dim)};
      std::memcpy(v.data(), val_.data(), size_t(dim_) * sizeof(double));
      std::vector<int32_t> idx(size_t(dim), 0);
      std::memcpy(idx.data(), idx_.data(), size_t(count_) * sizeof(int32_t));
      val_ = std::move(v);
      idx_ = std::move(idx);
    }
    dim_ = dim;
    limit_ = int(fill_ * dim);
    return;
  }
  double* const val = val_.data();
  if (indexed_) {
    int32_t* const idx = idx_.data();
    int n = 0;
    for (int k = 0; k < count_; ++k) {
      const int32_t i = idx[k];
      if (i < dim)
        idx[n++] = i;
      else
        val[i] = 0;
    }
    count_ = n;
  } else {
    std::memset(val + dim, 0, size_t(dim_ - dim) * sizeof(double));
  }
  dim_ = dim;
  limit_ = int(fill_ * dim);
  if (indexed_ && count_ > limit_) indexed_ = false;
}

void IndexedVector::clear() {
  double* const val = val_.data();
  if (indexed_) {
    const int32_t* const idx = idx_.data();
    for (int k = 0; k < count_; ++k) val[idx[k]] = 0;
  } else if (dim_) {
    std::memset(val, 0, size_t(dim_) * sizeof(double));
  }
  count_ = 0;
  indexed_ = true;
}

void IndexedVector::pack(double drop) {
  double* const val = val_.data();
  if (!indexed_) {
    // One pass: drop and rebuild the index together (as reindex()).
    int32_t* const idx = idx_.data();
    int n = 0;
    // Branch-free: dense results have an unpredictable zero pattern.
    for (int i = 0; i < dim_; ++i) {
      const double v = val[i];
      const bool keep = !(std::fabs(v) < drop);
      val[i] = keep ? v : 0.0;
      idx[n] = i;
      n += keep;
    }
    count_ = n;
    indexed_ = n <= limit_;
    return;
  }
  int32_t* const idx = idx_.data();
  int n = 0;
  for (int k = 0; k < count_; ++k) {
    const int i = idx[k];
    if (std::fabs(val[i]) < drop)
      val[i] = 0;
    else
      idx[n++] = i;
  }
  count_ = n;
}

void IndexedVector::reindex() {
  const double* const val = val_.data();
  int32_t* const idx = idx_.data();
  int n = 0;
  // The index array has dim slots, so the scan can always record; the mode
  // is decided afterwards.
  for (int i = 0; i < dim_; ++i)
    if (val[i] != 0) idx[n++] = i;
  count_ = n;
  indexed_ = n <= limit_;
}

void IndexedVector::assignIndex(const int32_t* list, int n) {
  if (n > limit_) {
    indexed_ = false;
    count_ = n;
    return;
  }
  if (list != idx_.data()) std::memcpy(idx_.data(), list, size_t(n) * sizeof(int32_t));
  count_ = n;
  indexed_ = true;
}

void IndexedVector::copyFrom(const IndexedVector& other) {
  if (other.indexed_) {
    const int32_t* const oidx = other.idx_.data();
    for (int k = 0; k < other.count_; ++k) {
      val_[oidx[k]] = other.val_[oidx[k]];
      idx_[k] = oidx[k];
    }
    count_ = other.count_;
    indexed_ = true;
  } else {
    std::memcpy(val_.data(), other.val_.data(), size_t(dim_) * sizeof(double));
    count_ = other.count_;
    indexed_ = false;
  }
}

}  // namespace pinlp
