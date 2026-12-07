# jsec2time

Convert seconds since 2000-01-01 00:00 UTC to calendar time.

```bash
./jsec2time <jsec>
```

The output fields are year, month, day, hour, minute, second and
fractional-second remainder.

Example:

```bash
./jsec2time 86401.25
```

Output:

```text
2000 1 2 0 0 1 0.25
```

See [time2jsec](time2jsec.md) for the inverse conversion.
