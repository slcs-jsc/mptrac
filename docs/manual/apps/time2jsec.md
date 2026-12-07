# time2jsec

Convert UTC calendar time to seconds since 2000-01-01 00:00 UTC.

```bash
./time2jsec <year> <mon> <day> <hour> <min> <sec> <remain>
```

The first six arguments specify integer calendar and clock fields.
`remain` is the fractional-second remainder, normally between 0 and 1
(exclusive of 1). The result is printed with two decimal places.
Supply valid calendar values; out-of-range fields may be normalized
without warning.

Example:

```bash
./time2jsec 2000 1 2 0 0 1 0.25
```

Output:

```text
86401.25
```

See [jsec2time](jsec2time.md) for the inverse conversion.
