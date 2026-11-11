# Exposure comparability

Measured metal values are not interchangeable. A value is comparable only with another value in
the same operational class, and only when the unit and the procedure are known. This check makes
that rule executable.

## What it checks

| check | what it catches | severity |
|---|---|---|
| unit/scale | a cohort whose median is more than fivefold from the other cohorts' median for the same element, which is what a percent-versus-g/kg mismatch looks like | high |
| method class | an element measured in more than one class (pseudo-total, total, extractable, labile), which may be listed together but never pooled | high |
| reagent not named | a label that fixes the class but not the procedure, for example `extractable, method code 66_1` | medium |
| range overlap | a cohort pair in the same class whose interquartile ranges barely overlap, so neither informs the other | medium |

`poolable_groups` returns, per element, the cohorts that share a class and may share an estimate.

## Usage

The check takes a cohort-element summary table with columns
`cohort, element, method, unit, n, median, q25, q75`:

```bash
python -m ampliconflow.publish.comparability cohort_elements.tsv --out comparability.md
```

Programmatic use:

```python
from ampliconflow.publish.comparability import ElementRecord, comparability_report, poolable_groups

records = [ElementRecord(cohort="LUCAS", element="Cu", method="aqua regia", unit="mg/kg",
                         n=655, median=11.3, q25=7.9, q75=18.3)]
print(comparability_report(records))
```

## Why the classes are what they are

Aqua regia and EPA 3051 leave much of the silicate lattice intact and recover the
anthropogenic and organically bound fraction; HF total dissolves silicates and adds the lithogenic
inventory; Mehlich-3, DTPA, EDTA and CaCl2 recover operationally labile pools that depend on the
reagent and on soil pH. A labile value is therefore conditional twice over, on the extractant and on
the soil.

The classes encode that, which is why the module refuses to merge them and why it demands a named
reagent rather than accepting a coded method.

## What it does not do

It does not correct anything. Values are never adjusted, imputed or harmonised; the check reports
what may be compared and refuses the rest. That is deliberate: a method difference changes the
definition of the exposure, not the noise around it.
