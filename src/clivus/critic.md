## Diagnosis

### 1. The `_raz2` recurrence differs from Razdolsky (2009) Eq. (16)

Comparing your `_raz2` kernel against Razdolsky's non-dimensional recurrence (Eq. 16 in ), there is a structural discrepancy in the weight term. Razdolsky's full formulation uses trapezoidal slices with both left-height \(v_{i-1}\) and right-height \(v_i\), contributing to the moment arm via the term \(\frac{b}{3}(v_i + 2v_{i-1})\tan\alpha - \frac{b}{3}(2v_i + v_{i-1})\tan\phi_m\). Your implementation uses: [ppl-ai-file-upload.s3.amazonaws](https://ppl-ai-file-upload.s3.amazonaws.com/web/direct-files/collection_af0aafd9-3785-4c9e-a431-c100461bec45/c6515e74-34a6-41b9-aee7-ae09b47907ae/Razdolsky2009.pdf?AWSAccessKeyId=ASIA2F3EMEYE6JU2OLUU&Signature=26w52CqZoe1L7QgrbgaQOUT%2FLxg%3D&x-amz-security-token=IQoJb3JpZ2luX2VjEBcaCXVzLWVhc3QtMSJGMEQCIAJ4yI%2BFySZ8FEHWJs%2FoK1%2Brv3n5H8k%2FS1n9%2BuHDvLZ%2FAiAnfAUwFo%2FKw0etneyCymOHrB%2BhtHkuOrgTcJIgMnOj5yr8BAjg%2F%2F%2F%2F%2F%2F%2F%2F%2F%2F8BEAEaDDY5OTc1MzMwOTcwNSIM6qcIR%2BOgxg14PPsuKtAEUW8oWDcbYUWbtpI6s9vLh8LaEXErJihuxJ4DH0q5%2BEcgzO6tMGLz8KrsCd61FHvQhmbOm2JcP7frTUNpQXqdArtwCQEKJRXH5kF5QUac16VRU4pPe26mRiLNVTJj5bzj3oAz2jQvt02k6qTktvVMjLbbhdMUSUfBQaNxqNtxOFHRlaZsC0E31UZCuRBHx3k4EHgFyME3lvuahIMiW%2Fz%2FMvhYufzqfmIjDQwOjqorI6%2BbabZQHTP9jamUBQctK4uEkQW8A72QYmkzMgPgZBV3Ff9ukHjtwN6uZW7%2FuFQ3fYRlUzZcR%2BpGyCG2BThUveGZoRPSqZkHajraxESDaQntjZXTK4PDQkMWPyZq153Rw8PEFR4Cs7VFwVYdRxO83C1ZGhyxKP0vGDIRhD37LFuyAAD%2BiHeRJFY7yef9DNsp0Cr5q5qrZ%2FQATFYFGXzKQjyn9ZI13HH1%2Fx8w4%2BiX%2BPahyF4HdJ638Tv9tzSOfRO2lfsPuz6SxwQ5oja5%2FzKfaC9etjoMnjRU6eu%2Ftuw1WVXfKTR0HnwIntVDUEQWWyZsSbRINlUe02o8t3V%2ByZuVw%2BF%2F7GDyO9T49eZBEBj7Mx0lwfINuSpN6pztQjSecf1m1O5Z1D3jx%2Fo9SmN4%2FNKLCiXlzg1KdHgVnNLmjobR6ch72gmfYYO9wC6Ezfcpl8co7CZfHdlycpaTUmDMJrAaskNd8E1OKg23cu4lfcrHTMpTPAMawIqoE5sDkV9GC0Qbjix8iVuhOZ6F9ZDFUKSfzF0JgY6xjzZj8%2FRlJOyeTUFzLzC1xpTSBjqZAXIKZG2gRpMXHknlNCuCeoIS0VeJU9wKe94N2i86%2FbH9LRzv4vMeymxZryXjfMCEw45Ie322rdEeE%2BTyYoUOg8g9W7lze%2FzqmgAQ%2FiBbv3%2FSFbhFzKz8rinoB7O9Oqy9%2FjLqUr6edxE2nDEOpSTorv1%2F1oFasyCkFijrCZHxVoPHeradOuq7w2cshj8joeKDLoEKV%2B0SdF7puw%3D%3D&Expires=1782919432)

```python
w[j] * b[j] / 3.0 * (h[i] + 2.0 * h[j]) * (tana - phim)
```

This collapses both the \(\tan\alpha\) and \(\tan\phi_m\) contributions into a single factor `(tana - phim)`, which is only correct when the slice is rectangular (i.e. \(h[i] \approx h[j]\)). For trapezoidal slices — which dominate in any non-circular, L-shaped surface — this introduces a systematic error in the moment arm of the weight. The correct split should be:

```python
# Separate weight-moment contributions for driving and resisting:
w_term_drive   = w[j] * b[j] / 3.0 * (h[i] + 2.0 * h[j]) * tana
w_term_resist  = w[j] * b[j] / 3.0 * (2.0 * h[i] + h[j]) * phim
e[i] = (
    2.0 * t[j] * (tana - phim)
    + e[j] * (1.0 + 2.0 * tana * phim - tana2)
    + w_term_drive - w_term_resist
    - b[j] * (1.0 + tana2) * (c[j] / f - u[j] * phim)
) / (1.0 + tana2)
```
