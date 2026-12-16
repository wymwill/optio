#include "optio/chain.hpp"

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <string_view>

namespace optio {

namespace {

bool is_blank(char ch) noexcept { return ch == ' ' || ch == '\t' || ch == '\r'; }

std::string_view trim(std::string_view s) noexcept {
  while (!s.empty() && is_blank(s.front())) s.remove_prefix(1);
  while (!s.empty() && is_blank(s.back())) s.remove_suffix(1);
  return s;
}

char lower(char ch) noexcept { return ch >= 'A' && ch <= 'Z' ? static_cast<char>(ch + 32) : ch; }

bool equals_ignoring_case(std::string_view a, std::string_view b) noexcept {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (lower(a[i]) != lower(b[i])) return false;
  }
  return true;
}

// Splits line on ',' into at most kMaxChainFields trimmed fields. Returns the field count, or
// -1 if the line is too long or has too many fields.
int split(std::string_view line, std::string_view (&fields)[kMaxChainFields]) noexcept {
  if (line.size() > kMaxChainLine) return -1;
  int count = 0;
  while (true) {
    if (count == kMaxChainFields) return -1;
    const std::size_t comma = line.find(',');
    fields[count++] = trim(line.substr(0, comma));
    if (comma == std::string_view::npos) return count;
    line.remove_prefix(comma + 1);
  }
}

// strtod needs a terminated string, so the field is copied to a small buffer first. A number
// longer than the buffer is rejected rather than truncated.
bool parse_number(std::string_view field, double& out) noexcept {
  char buffer[64];
  if (field.empty() || field.size() >= sizeof buffer) return false;
  std::memcpy(buffer, field.data(), field.size());
  buffer[field.size()] = '\0';
  char* end = nullptr;
  const double value = std::strtod(buffer, &end);
  if (end != buffer + field.size()) return false;
  out = value;
  return true;
}

bool parse_type(std::string_view field, OptionType& out) noexcept {
  if (equals_ignoring_case(field, "call") || equals_ignoring_case(field, "c")) {
    out = OptionType::Call;
    return true;
  }
  if (equals_ignoring_case(field, "put") || equals_ignoring_case(field, "p")) {
    out = OptionType::Put;
    return true;
  }
  return false;
}

}  // namespace

bool is_chain_comment(std::string_view line) noexcept {
  const std::string_view s = trim(line);
  return s.empty() || s.front() == '#';
}

bool parse_chain_header(std::string_view line, ChainLayout& out) noexcept {
  std::string_view fields[kMaxChainFields];
  const int count = split(line, fields);
  if (count < 0) return false;
  ChainLayout layout;
  layout.fields = count;
  struct Name {
    std::string_view name;
    int ChainLayout::* column;
  };
  static constexpr Name kNames[] = {{"strike", &ChainLayout::strike},
                                    {"type", &ChainLayout::type},
                                    {"expiry", &ChainLayout::expiry},
                                    {"bid", &ChainLayout::bid},
                                    {"ask", &ChainLayout::ask}};
  for (int i = 0; i < count; ++i) {
    for (const Name& n : kNames) {
      if (!equals_ignoring_case(fields[i], n.name)) continue;
      if (layout.*n.column >= 0) return false;  // repeated
      layout.*n.column = i;
    }
  }
  for (const Name& n : kNames) {
    if (layout.*n.column < 0) return false;  // missing
  }
  out = layout;
  return true;
}

bool parse_chain_row(std::string_view line, const ChainLayout& layout, ChainQuote& out) noexcept {
  std::string_view fields[kMaxChainFields];
  const int count = split(line, fields);
  if (count < 0 || count != layout.fields) return false;
  for (const int column : {layout.strike, layout.type, layout.expiry, layout.bid, layout.ask}) {
    if (column < 0 || column >= count) return false;
  }
  ChainQuote q;
  if (!parse_type(fields[layout.type], q.type) || !parse_number(fields[layout.strike], q.strike) ||
      !parse_number(fields[layout.expiry], q.expiry) || !parse_number(fields[layout.bid], q.bid) ||
      !parse_number(fields[layout.ask], q.ask)) {
    return false;
  }
  out = q;
  return true;
}

double chain_mid(double bid, double ask) noexcept {
  // Written so a NaN bid or ask fails the test.
  if (bid >= 0.0 && bid <= ask && std::isfinite(ask)) return 0.5 * (bid + ask);
  return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace optio
