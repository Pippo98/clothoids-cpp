// Fixed capacity vector with inline storage, for builds without heap.
#pragma once

#include <array>
#include <cstddef>

#include "clothoids/config.hpp"

namespace clothoids {

  template <class T, std::size_t N>
  class StaticVector {
   public:
    using value_type     = T;
    using size_type      = std::size_t;
    using iterator       = T *;
    using const_iterator = const T *;

    [[nodiscard]] static constexpr size_type capacity() noexcept {
      return N;
    }
    [[nodiscard]] constexpr size_type size() const noexcept {
      return m_size;
    }
    [[nodiscard]] constexpr bool empty() const noexcept {
      return m_size == 0;
    }

    [[nodiscard]] constexpr T *data() noexcept {
      return m_data.data();
    }
    [[nodiscard]] constexpr const T *data() const noexcept {
      return m_data.data();
    }
    [[nodiscard]] constexpr iterator begin() noexcept {
      return data();
    }
    [[nodiscard]] constexpr iterator end() noexcept {
      return data() + m_size;
    }
    [[nodiscard]] constexpr const_iterator begin() const noexcept {
      return data();
    }
    [[nodiscard]] constexpr const_iterator end() const noexcept {
      return data() + m_size;
    }

    [[nodiscard]] constexpr T &operator[](size_type i) noexcept {
      CLOTHOIDS_ASSERT(i < m_size);
      return m_data[i];
    }
    [[nodiscard]] constexpr const T &operator[](size_type i) const noexcept {
      CLOTHOIDS_ASSERT(i < m_size);
      return m_data[i];
    }
    [[nodiscard]] constexpr T &front() noexcept {
      return (*this)[0];
    }
    [[nodiscard]] constexpr const T &front() const noexcept {
      return (*this)[0];
    }
    [[nodiscard]] constexpr T &back() noexcept {
      return (*this)[m_size - 1];
    }
    [[nodiscard]] constexpr const T &back() const noexcept {
      return (*this)[m_size - 1];
    }

    // Returns false (and does nothing) when the vector is full.
    constexpr bool push_back(const T &value) noexcept {
      if (m_size == N) {
        return false;
      }
      m_data[m_size++] = value;
      return true;
    }
    constexpr void pop_back() noexcept {
      CLOTHOIDS_ASSERT(m_size > 0);
      --m_size;
    }
    constexpr void clear() noexcept {
      m_size = 0;
    }
    // Returns false (and does nothing) when n exceeds the capacity.
    constexpr bool resize(size_type n) noexcept {
      if (n > N) {
        return false;
      }
      for (size_type i = m_size; i < n; ++i) {
        m_data[i] = T{};
      }
      m_size = n;
      return true;
    }

   private:
    std::array<T, N> m_data{};
    size_type m_size{ 0 };
  };

}  // namespace clothoids
