#pragma once

#include <memory>
#include <optional>
#include <utility>

namespace OpenMagnetics {

// A std::optional whose value lives on the heap: the object holding it stays small wherever it is a local or a by-value
// argument. Copying copies the value, so two holders never share one. Moving takes it and leaves the source empty
// (a moved-from std::optional would keep a moved-from value).
template <typename T>
class HeapOptional {
  private:
    std::unique_ptr<T> _value;

    T& checked() const {
        if (!_value) {
            throw std::bad_optional_access();
        }
        return *_value;
    }

  public:
    HeapOptional() = default;
    HeapOptional(const HeapOptional& other) : _value(other._value ? std::make_unique<T>(*other._value) : nullptr) {}
    HeapOptional(HeapOptional&&) noexcept = default;
    HeapOptional(const std::optional<T>& value) : _value(value ? std::make_unique<T>(*value) : nullptr) {}
    ~HeapOptional() = default;

    HeapOptional& operator=(const HeapOptional& other) {
        if (this != &other) {
            _value = other._value ? std::make_unique<T>(*other._value) : nullptr;
        }
        return *this;
    }
    HeapOptional& operator=(HeapOptional&&) noexcept = default;
    HeapOptional& operator=(const T& value) {
        _value = std::make_unique<T>(value);   // copied before the old value goes, which `value` may be part of
        return *this;
    }

    bool has_value() const { return _value != nullptr; }
    explicit operator bool() const { return has_value(); }
    T& value() { return checked(); }
    const T& value() const { return checked(); }
    T* operator->() { return &checked(); }
    const T* operator->() const { return &checked(); }
};

} // namespace OpenMagnetics
