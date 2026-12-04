"""Brazilian working days per month (shared by the Painel scripts; imported through sys.path).

Working day = Monday to Friday, except the national holidays: 1 Jan, 21 Apr, 1 May, 7 Sep, 12 Oct, 2 Nov,
15 Nov, 25 Dec, 20 Nov (from 2024), Good Friday and Corpus Christi, plus Carnival Monday and Tuesday (an optional
day off in law, but services close). State and municipal holidays are not included.
"""
import calendar
import datetime as dt


def easter(y):
    """Easter Sunday (anonymous Gregorian algorithm)."""
    a, b, c = y % 19, y // 100, y % 100
    d, e, f = b // 4, b % 4, (b + 8) // 25
    g = (b - f + 1) // 3
    h = (19 * a + b - d - g + 15) % 30
    i, k = c // 4, c % 4
    l_ = (32 + 2 * e + 2 * i - h - k) % 7
    n = (a + 11 * h + 22 * l_) // 451
    return dt.date(y, (h + l_ - 7 * n + 114) // 31, (h + l_ - 7 * n + 114) % 31 + 1)


def holidays(y):
    """National holidays and Carnival (Monday, Tuesday) of year y."""
    e = easter(y)
    fixed = [(1, 1), (4, 21), (5, 1), (9, 7), (10, 12), (11, 2), (11, 15), (12, 25)] + ([(11, 20)] if y >= 2024 else [])
    return ({dt.date(y, mo, d) for mo, d in fixed} | {e - dt.timedelta(days=k) for k in (48, 47, 2)}
            | {e + dt.timedelta(days=60)})


def working_days(y, mo):
    """Number of working days in month mo of year y."""
    h = holidays(y)
    return sum(1 for d in range(1, calendar.monthrange(y, mo)[1] + 1)
               if dt.date(y, mo, d).weekday() < 5 and dt.date(y, mo, d) not in h)
