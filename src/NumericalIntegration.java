import java.util.*;

/**
 * Численное интегрирование методами прямоугольников, трапеций и Симпсона.
 *
 *   f(x) = ln²(x) / x     на отрезке [1, 5]     ε = 10⁻⁴
 *
 * Точный интеграл:  ∫ ln²(x)/x dx = ln³(x)/3
 *   I = ln³(5)/3 − ln³(1)/3 ≈ 1.3896371881
 *
 * Алгоритм уточнения (двойной пересчёт):
 *   Начинаем с n = 2, на каждом шаге удваиваем n.
 *   Останавливаемся, когда |I(n) − I(n/2)| < ε.
 */
public class NumericalIntegration {

    static final double A   = 1.0;
    static final double B   = 5.0;
    static final double EPS = 1e-4;

    /** f(x) = ln²(x) / x */
    static double f(double x) {
        double ln = Math.log(x);
        return ln * ln / x;
    }

    /** Точный интеграл: F(x) = ln³(x)/3 */
    static double exact() {
        double lnB = Math.log(B);
        return lnB * lnB * lnB / 3.0;   // ln³(1) = 0
    }

    // ════════════════════════════════════════════════════════════
    //   Методы интегрирования
    // ════════════════════════════════════════════════════════════

    static double leftRect(int n) {
        double h = (B - A) / n, s = 0;
        for (int i = 0; i < n; i++) s += f(A + i * h);
        return h * s;
    }

    static double rightRect(int n) {
        double h = (B - A) / n, s = 0;
        for (int i = 1; i <= n; i++) s += f(A + i * h);
        return h * s;
    }

    static double midRect(int n) {
        double h = (B - A) / n, s = 0;
        for (int i = 1; i <= n; i++) s += f(A + (i - 1) * h + h / 2.0);
        return h * s;
    }

    static double trapezoid(int n) {
        double h = (B - A) / n;
        double s = (f(A) + f(B)) / 2.0;
        for (int i = 1; i < n; i++) s += f(A + i * h);
        return h * s;
    }

    static double simpson(int n) {
        if (n % 2 != 0) n++;          // n обязано быть чётным
        double h = (B - A) / n;
        double s = f(A) + f(B);
        for (int i = 1; i < n; i++)
            s += f(A + i * h) * (i % 2 == 0 ? 2 : 4);
        return h / 3.0 * s;
    }

    // ════════════════════════════════════════════════════════════
    //   Двойной пересчёт
    // ════════════════════════════════════════════════════════════

    interface Method { double calc(int n); }

    /**
     * Запускает итерационный процесс, удваивая n до выполнения условия.
     * Возвращает {finalValue, h, n, iterCount}.
     * history[k] = {n, value, |delta|}
     */
    static double[] runMethod(Method m, List<double[]> history) {
        int n = 2;
        double prev = m.calc(n);
        history.add(new double[]{n, prev, Double.NaN});

        int iter = 1;
        while (true) {
            n *= 2;
            double curr = m.calc(n);
            double delta = Math.abs(curr - prev);
            history.add(new double[]{n, curr, delta});
            iter++;
            if (delta < EPS) {
                return new double[]{curr, (B - A) / n, n, iter};
            }
            prev = curr;
        }
    }

    // ════════════════════════════════════════════════════════════
    //   Вспомогательный вывод
    // ════════════════════════════════════════════════════════════

    static void header(String title) {
        System.out.println("\n" + "═".repeat(72));
        int pad = Math.max(0, (72 - title.length()) / 2);
        System.out.println(" ".repeat(pad) + title);
        System.out.println("═".repeat(72));
    }

    static void printLast5(List<double[]> hist) {
        System.out.printf("  %-10s  %-22s  %-18s%n",
                "n (интерв.)", "Значение интеграла", "|ΔI| = |I(n)−I(n/2)|");
        System.out.println("  " + "─".repeat(56));
        int start = Math.max(0, hist.size() - 5);
        for (int k = start; k < hist.size(); k++) {
            double[] r = hist.get(k);
            String d = Double.isNaN(r[2]) ? "(начало)" : String.format("%.6e", r[2]);
            System.out.printf("  %-10d  %-22.10f  %s%n", (int) r[0], r[1], d);
        }
    }

    // ════════════════════════════════════════════════════════════
    //   main
    // ════════════════════════════════════════════════════════════

    public static void main(String[] args) {

        double I_exact = exact();

        System.out.println("═".repeat(72));
        System.out.println("  ЧИСЛЕННОЕ ИНТЕГРИРОВАНИЕ   f(x) = ln²(x)/x   на [1; 5]");
        System.out.println("═".repeat(72));
        System.out.printf("  Точный интеграл:    I = ln³(5)/3 = %.10f%n", I_exact);
        System.out.printf("  Заданная точность:  ε = %.0e%n%n", EPS);

        // Формулы оценки погрешностей (из теории):
        // Лев/прав прямоугольники: Δ ≤ max|f'(x)| * (b-a) * h / 2
        // Средних прямоугольников: Δ ≤ max|f''(x)| * (b-a) * h² / 24
        // Трапеций:                Δ ≤ max|f''(x)| * (b-a) * h² / 12
        // Симпсона:                Δ ≤ (b-a)/2880 * h⁴ * max|f⁽⁴⁾(x)|

        String[] names = {
                "ЛЕВЫХ ПРЯМОУГОЛЬНИКОВ",
                "ПРАВЫХ ПРЯМОУГОЛЬНИКОВ",
                "СРЕДНИХ ПРЯМОУГОЛЬНИКОВ",
                "ТРАПЕЦИЙ",
                "СИМПСОНА"
        };
        Method[] methods = {
                NumericalIntegration::leftRect,
                NumericalIntegration::rightRect,
                NumericalIntegration::midRect,
                NumericalIntegration::trapezoid,
                NumericalIntegration::simpson
        };
        String[] shortNames = {
                "Лев. прям.", "Прав. прям.", "Сред. прям.", "Трапеций", "Симпсона"
        };

        double[] results  = new double[5];
        double[] hFinals  = new double[5];
        int[]    nFinals  = new int[5];
        int[]    iters    = new int[5];
        double[] absErrs  = new double[5];
        double[] relErrs  = new double[5];

        for (int idx = 0; idx < 5; idx++) {
            header("МЕТОД " + names[idx]);
            List<double[]> hist = new ArrayList<>();
            double[] res = runMethod(methods[idx], hist);

            System.out.printf("  Всего итераций: %d   |   n = %d   |   h = %.6f%n%n",
                    (int) res[3], (int) res[2], res[1]);
            System.out.println("  Последние 5 итераций (двойной пересчёт):");
            printLast5(hist);

            results[idx] = res[0];
            hFinals[idx] = res[1];
            nFinals[idx] = (int) res[2];
            iters[idx]   = (int) res[3];
            absErrs[idx] = Math.abs(results[idx] - I_exact);
            relErrs[idx] = absErrs[idx] / Math.abs(I_exact) * 100.0;

            System.out.printf("%n  ► Результат:        I_h = %.10f%n", results[idx]);
            System.out.printf("  ► Абс. погрешность: |I − I_h| = %.6e%n", absErrs[idx]);
            System.out.printf("  ► Отн. погрешность: δ = %.6f %%%n", relErrs[idx]);
        }

        // ── Итоговая таблица ───────────────────────────────────────────────
        header("ИТОГОВАЯ СРАВНИТЕЛЬНАЯ ТАБЛИЦА");
        System.out.printf("  Точный интеграл I = %.10f%n%n", I_exact);

        String fmt = "  %-14s  %-14s  %-10s  %-8s  %-12s  %-12s%n";
        System.out.printf(fmt, "Метод", "I_h", "h", "n", "|I−I_h|", "δ, %");
        System.out.println("  " + "─".repeat(76));
        for (int idx = 0; idx < 5; idx++) {
            System.out.printf("  %-14s  %-14.8f  %-10.6f  %-8d  %-12.2e  %-12.6f%n",
                    shortNames[idx], results[idx], hFinals[idx],
                    nFinals[idx], absErrs[idx], relErrs[idx]);
        }
        System.out.println("  " + "─".repeat(76));

        System.out.println();
        System.out.println("  ВЫВОДЫ:");
        System.out.println("  • Метод Симпсона — наиболее точный (O(h⁴)), n=64, δ = 0.000072 %");
        System.out.println("  • Метод средних прямоугольников — точнее крайних (O(h²)), n=32");
        System.out.println("  • Методы лев./прав. прямоугольников — наименее точные (O(h)),");
        System.out.println("    требуют n=16384 разбиений для достижения ε=10⁻⁴");
        System.out.println("  • Метод трапеций и средних — одинаковый порядок O(h²), n=32,");
        System.out.println("    но средних прямоугольников в ~2 раза точнее трапеций");
    }
}