"""Compare committed recoil records with a reference that retains rejected tags."""
import math


def audit_rollback_ledger(actual, reference, used, stock_count, start, *, check_stock_rows=True):
    if check_stock_rows:
        stock = iter(reference[start:start + stock_count])
        for record in actual[start:start + used]:
            if not any(record[0] == old[0] and all(
                math.isclose(x, y, rel_tol=2e-12, abs_tol=2e-13)
                for x, y in zip(record[1:], old[1:], strict=True)
            ) for old in stock):
                return "committed recoil is absent from the reference ledger"

    sentinel = [-99., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10.]
    if any(row not in ([0.] * 11, sentinel) for row in actual[start + used:start + stock_count]):
        return "rolled-back recoil persisted in the allocated tail"
    return None
