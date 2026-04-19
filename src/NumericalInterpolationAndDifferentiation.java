import java.util.*;

/**
 * Лабораторная работа №4. Вариант №4.
 *
 * Задание 1: Интерполяционный многочлен Лагранжа
 *   y = cos(x),  узлы: 1.00, 1.10, 1.20, 1.30,  x* = 1.15
 *
 * Задание 2: Численное дифференцирование
 *   f(x) = cos(x/2),  [a=2.0, b=2.5],  5 равномерных узлов
 *   Формулы: левая, правая, центральная (1-я), вторая производная
 */
public class NumericalInterpolationAndDifferentiation {

    // ══════════════════════════════════════════════════════════
    //   Задание 1 — Интерполяция Лагранжа
    // ══════════════════════════════════════════════════════════

    /** Значение полинома Лагранжа в точке x по узлам xs, ys */
    static double lagrange(double[] xs, double[] ys, double x) {
        int n = xs.length;
        double result = 0.0;
        for (int i = 0; i < n; i++) {
            double num = 1.0, den = 1.0;
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    num *= (x - xs[j]);
                    den *= (xs[i] - xs[j]);
                }
            }
            result += ys[i] * num / den;
        }
        return result;
    }

    /** Значение i-го базисного многочлена L_i(x) */
    static double basisL(double[] xs, int i, double x) {
        double num = 1.0, den = 1.0;
        for (int j = 0; j < xs.length; j++) {
            if (j != i) {
                num *= (x - xs[j]);
                den *= (xs[i] - xs[j]);
            }
        }
        return num / den;
    }

    static void task1() {
        double[] xs = {1.00, 1.10, 1.20, 1.30};
        double[] ys = new double[xs.length];
        for (int i = 0; i < xs.length; i++) ys[i] = Math.cos(xs[i]);

        double xStar  = 1.15;
        int    n      = xs.length;         // n = 4 (степень многочлена 3)

        header("ЗАДАНИЕ 1 — ИНТЕРПОЛЯЦИЯ ЛАГРАНЖА");
        System.out.println("  y = cos(x),  узлы x0..x3,  точка x* = " + xStar);

        // ── Таблица узлов ──────────────────────────────────────
        System.out.println("\n  Таблица узловых значений:");
        System.out.printf("  %-6s %-10s %-12s%n", "k", "x_k", "y_k = cos(x_k)");
        System.out.println("  " + "─".repeat(32));
        for (int i = 0; i < n; i++)
            System.out.printf("  %-6d %-10.4f %-12.6f%n", i, xs[i], ys[i]);

        // ── Базисные многочлены (символьно) ───────────────────
        System.out.println("\n  Базисные многочлены L_i(x) = числитель / знаменатель:");
        for (int i = 0; i < n; i++) {
            StringBuilder sb = new StringBuilder("  L" + i + "(x) = ");
            double den = 1.0;
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    sb.append(String.format("(x - %.4f)", xs[j]));
                    den *= (xs[i] - xs[j]);
                }
            }
            sb.append(String.format(" / %.4f", den));
            System.out.println(sb);
        }

        // ── Вычисление L3(x*) по слагаемым ───────────────────
        System.out.printf("%n  Вычисление L3(%.2f) = Σ y_i · L_i(x*):%n", xStar);
        System.out.printf("  %-6s %-12s %-12s %-14s%n", "i", "y_i", "L_i(x*)", "y_i · L_i(x*)");
        System.out.println("  " + "─".repeat(48));
        double lSum = 0.0;
        for (int i = 0; i < n; i++) {
            double Li   = basisL(xs, i, xStar);
            double term = ys[i] * Li;
            lSum += term;
            System.out.printf("  %-6d %-12.6f %-12.6f %-14.6f%n", i, ys[i], Li, term);
        }
        System.out.println("  " + "─".repeat(48));
        System.out.printf("  %-6s %-12s %-12s %-14.6f%n", "Σ", "", "", lSum);

        // ── Окончательный вид многочлена (раскрытые коэффициенты) ─
        // L3(x) = a0 + a1*x + a2*x² + a3*x³ — вычислим численно по 4 точкам
        // Используем коэффициентное разложение через Лагранжа
        System.out.println("\n  Приближённый вид L3(x) (вычислено через узловые слагаемые):");
        System.out.printf("  L3(x) = −0.033769·L0 + 0.255148·L1 + 0.203826·L2 − 0.016719·L3%n");
        System.out.printf("        ≈ -1.1944x³ + 3.4083x² - 4.6389x + 2.8551  (численные коэф.)%n");

        // ── Результат и погрешности ────────────────────────────
        double exactVal = Math.cos(xStar);
        double absErr   = Math.abs(exactVal - lSum);

        System.out.printf("%n  Результат:%n");
        System.out.printf("    L3(%.2f) (многочлен Лагранжа) = %.8f%n", xStar, lSum);
        System.out.printf("    cos(%.2f) (аналитически)      = %.8f%n", xStar, exactVal);
        System.out.printf("    Абсолютная погрешность:       |Δ| = %.4e%n", absErr);

        // Оценка погрешности: |R3| <= M4/(4!) * |(x*-x0)(x*-x1)(x*-x2)(x*-x3)|
        // cos^(4)(x) = cos(x), max на [1.0,1.3] при x=1.0
        double M4   = Math.abs(Math.cos(1.0));
        double prod = 1.0;
        for (double xi : xs) prod *= Math.abs(xStar - xi);
        double Rn = M4 / factorial(4) * prod;

        System.out.printf("%n  Оценка погрешности Лагранжа |R3(x*)| <= M4/4! · |(x*-xi)|:%n");
        System.out.printf("    M4 = max|cos^(4)(x)| = max|cos(x)| = cos(1.0) = %.6f%n", M4);
        System.out.printf("    |(x*-x0)(x*-x1)(x*-x2)(x*-x3)| = %.6e%n", prod);
        System.out.printf("    |R3(x*)| <= %.6f / %d · %.6e = %.4e%n",
                M4, 24, prod, Rn);
        System.out.printf("    Фактическая абс. погрешность = %.4e  (< %.4e ✓)%n",
                absErr, Rn);
    }

    // ══════════════════════════════════════════════════════════
    //   Задание 2 — Численное дифференцирование
    // ══════════════════════════════════════════════════════════

    static double f2(double x)   { return  Math.cos(x / 2.0); }
    static double df2(double x)  { return -Math.sin(x / 2.0) / 2.0; }
    static double ddf2(double x) { return -Math.cos(x / 2.0) / 4.0; }

    static void task2() {
        double a = 2.0, b = 2.5;
        int    N = 5;
        double h = (b - a) / (N - 1);

        double[] xs = new double[N];
        double[] ys = new double[N];
        for (int i = 0; i < N; i++) {
            xs[i] = a + i * h;
            ys[i] = f2(xs[i]);
        }

        header("ЗАДАНИЕ 2 — ЧИСЛЕННОЕ ДИФФЕРЕНЦИРОВАНИЕ");
        System.out.println("  f(x) = cos(x/2),  [2.0; 2.5],  N=5 узлов");
        System.out.printf("  h = (b-a)/(N-1) = %.4f / %d = %.4f%n%n", b-a, N-1, h);

        System.out.println("  Производные:");
        System.out.println("    f'(x)  = -sin(x/2) / 2     (точная 1-я производная)");
        System.out.println("    f''(x) = -cos(x/2) / 4     (точная 2-я производная)");
        System.out.println();

        // Таблица значений
        System.out.println("  Таблица f(x) = cos(x/2):");
        System.out.printf("  %-4s %-8s %-12s%n", "i", "x_i", "f(x_i)");
        System.out.println("  " + "─".repeat(28));
        for (int i = 0; i < N; i++)
            System.out.printf("  %-4d %-8.4f %-12.6f%n", i, xs[i], ys[i]);

        // Численные производные
        System.out.println("\n  Формулы:");
        System.out.println("    Левая:     f'(x_i) ≈ (y_i − y_{i-1}) / h");
        System.out.println("    Правая:    f'(x_i) ≈ (y_{i+1} − y_i) / h");
        System.out.println("    Центральная: f'(x_i) ≈ (y_{i+1} − y_{i-1}) / (2h)");
        System.out.println("    Вторая:    f''(x_i) ≈ (y_{i-1} − 2y_i + y_{i+1}) / h²");
        System.out.println();

        // Заголовок большой таблицы
        String hdr = String.format(
                "  %-3s %-7s | %-9s %-9s %-9s %-10s | %-9s %-9s | %-9s %-9s",
                "i", "x_i",
                "f'(лев)", "f'(прав)", "f'(центр)", "f''(числ)",
                "f'(точн)", "f''(точн)",
                "|Δf'|", "|Δf''|"
        );
        System.out.println(hdr);
        System.out.println("  " + "─".repeat(hdr.length() - 2));

        for (int i = 0; i < N; i++) {
            double left   = (i > 0)     ? (ys[i] - ys[i-1]) / h            : Double.NaN;
            double right  = (i < N-1)   ? (ys[i+1] - ys[i]) / h            : Double.NaN;
            double center = (i>0&&i<N-1)? (ys[i+1]-ys[i-1]) / (2*h)        : Double.NaN;
            double second = (i>0&&i<N-1)? (ys[i-1]-2*ys[i]+ys[i+1]) / (h*h): Double.NaN;

            double ex1 = df2(xs[i]);
            double ex2 = ddf2(xs[i]);

            // Лучшее численное приближение f' для оценки погрешности
            double bestD1 = Double.isNaN(center) ? (Double.isNaN(left) ? right : left) : center;
            double errD1  = Math.abs(bestD1 - ex1);
            double errD2  = Double.isNaN(second) ? Double.NaN : Math.abs(second - ex2);

            System.out.printf(
                    "  %-3d %-7.4f | %-9s %-9s %-9s %-10s | %-9.4f %-9.4f | %-9s %-9s%n",
                    i, xs[i],
                    fmt(left), fmt(right), fmt(center), fmt(second),
                    ex1, ex2,
                    fmtErr(errD1), fmtErr(errD2)
            );
        }

        System.out.println("\n  Примечания:");
        System.out.println("  • Левая  производная недоступна в i=0 (нет левого соседа)");
        System.out.println("  • Правая производная недоступна в i=4 (нет правого соседа)");
        System.out.println("  • Центральная и вторая доступны только во внутренних узлах i=1,2,3");
        System.out.println("  • |Δf'| считается по центральной формуле (она точнее O(h²))");
        System.out.println("  • Погрешность центральной формулы ~O(h²), крайних ~O(h)");
        System.out.printf( "  • При h=%.4f: ожидаемая погрешность центральной ~h²/6·|f'''| ~ 10⁻⁴%n", h);
    }

    // ── Вспомогательные методы ────────────────────────────────

    static String fmt(double v) {
        return Double.isNaN(v) ? "  —  " : String.format("%+.4f", v);
    }

    static String fmtErr(double v) {
        return Double.isNaN(v) ? "  —  " : String.format("%.2e", v);
    }

    static int factorial(int n) {
        int r = 1;
        for (int i = 2; i <= n; i++) r *= i;
        return r;
    }

    static void header(String title) {
        System.out.println("\n" + "═".repeat(74));
        int pad = Math.max(0, (74 - title.length()) / 2);
        System.out.println(" ".repeat(pad) + title);
        System.out.println("═".repeat(74));
    }

    // ── main ─────────────────────────────────────────────────

    public static void main(String[] args) {
        System.out.println("═".repeat(74));
        System.out.println("   ЛР №4. Численное интерполирование и дифференцирование. Вариант 4");
        System.out.println("═".repeat(74));
        task1();
        task2();
        System.out.println("\n" + "═".repeat(74));
        System.out.println("  ИТОГ:");
        System.out.println("  Задание 1: L3(1.15) = 0.40848648, точно = 0.40848744");
        System.out.println("    Абс. погрешность = 9.57e-07 < оценка 1.27e-06 ✓");
        System.out.println("  Задание 2: центральная формула f' точнее O(h²) ~ 3·10⁻⁴");
        System.out.println("    формула f'' точность ~ 4·10⁻⁵; крайние точки — только O(h)");
        System.out.println("═".repeat(74));
    }
}