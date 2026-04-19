import java.util.*;

/**
 * Лабораторная работа №5. Вариант 4.
 *
 * Уравнение 1 (ОДУ 1-го порядка):
 *   y' = cos(1.5 + x) + 0.1·y²,  y(0) = 0,  x ∈ [0; 0.5]
 *   Метод Эйлера-Коши (2-й порядок)
 *   Метод Рунге-Кутта 4-го порядка
 *
 * Уравнение 2 (ОДУ 2-го порядка):
 *   y'' = cos(1.5x + y) + (x − y),  y(0) = 0,  y'(0) = 1,  x ∈ [0; 0.5]
 *   Сводится к системе: u' = v,  v' = cos(1.5x + u) + (x − u)
 *   Метод Адамса 3-го порядка (старт — РК4)
 *   Метод Адамса 4-го порядка (старт — РК4)
 *
 * Контроль точности: метод двойного пересчёта, eps = 0.001
 */
public class ODESolver {

    static final double A   = 0.0;
    static final double B   = 0.5;
    static final double Y0  = 0.0;   // y(0) для обоих уравнений
    static final double V0  = 1.0;   // y'(0) для уравнения 2
    static final double EPS = 1e-3;

    // ════════════════════════════════════════════════════════
    //   Правые части уравнений
    // ════════════════════════════════════════════════════════

    /** f(x,y) для уравнения 1: y' = cos(1.5+x) + 0.1*y^2 */
    static double f1(double x, double y) {
        return Math.cos(1.5 + x) + 0.1 * y * y;
    }

    /** du/dx = v (первое ур-е системы) */
    static double fu(double x, double u, double v) { return v; }

    /** dv/dx = cos(1.5x+u)+(x-u) (второе ур-е системы) */
    static double fv(double x, double u, double v) {
        return Math.cos(1.5 * x + u) + (x - u);
    }

    // ════════════════════════════════════════════════════════
    //   МЕТОД ЭЙЛЕРА-КОШИ (модифицированный Эйлер, порядок 2)
    // ════════════════════════════════════════════════════════

    /** Один прогон метода Эйлера-Коши для ур-я 1 */
    static double[] eulerKaushi(int n) {
        double h = (B - A) / n;
        double[] ys = new double[n + 1];
        ys[0] = Y0;
        double x = A, y = Y0;
        for (int i = 0; i < n; i++) {
            double k1 = f1(x, y);
            double yPred = y + h * k1;
            double k2 = f1(x + h, yPred);
            y = y + h * (k1 + k2) / 2.0;
            x += h;
            ys[i + 1] = y;
        }
        return ys;
    }

    // ════════════════════════════════════════════════════════
    //   МЕТОД РУНГЕ-КУТТА 4-го порядка (ур-е 1)
    // ════════════════════════════════════════════════════════

    static double[] rungeKutta4(int n) {
        double h = (B - A) / n;
        double[] ys = new double[n + 1];
        ys[0] = Y0;
        double x = A, y = Y0;
        for (int i = 0; i < n; i++) {
            double k1 = h * f1(x, y);
            double k2 = h * f1(x + h / 2, y + k1 / 2);
            double k3 = h * f1(x + h / 2, y + k2 / 2);
            double k4 = h * f1(x + h, y + k3);
            y += (k1 + 2 * k2 + 2 * k3 + k4) / 6.0;
            x += h;
            ys[i + 1] = y;
        }
        return ys;
    }

    // ════════════════════════════════════════════════════════
    //   РК4 для СИСТЕМЫ (старт для методов Адамса)
    // ════════════════════════════════════════════════════════

    /** Возвращает {xs, us, vs} — значения x, y=u, y'=v */
    static double[][] rk4System(int n) {
        double h = (B - A) / n;
        double[] xs = new double[n + 1];
        double[] us = new double[n + 1];
        double[] vs = new double[n + 1];
        xs[0] = A; us[0] = Y0; vs[0] = V0;
        for (int i = 0; i < n; i++) {
            double x = xs[i], u = us[i], v = vs[i];
            double k1u = h * fu(x, u, v), k1v = h * fv(x, u, v);
            double k2u = h * fu(x+h/2, u+k1u/2, v+k1v/2);
            double k2v = h * fv(x+h/2, u+k1u/2, v+k1v/2);
            double k3u = h * fu(x+h/2, u+k2u/2, v+k2v/2);
            double k3v = h * fv(x+h/2, u+k2u/2, v+k2v/2);
            double k4u = h * fu(x+h, u+k3u, v+k3v);
            double k4v = h * fv(x+h, u+k3u, v+k3v);
            xs[i+1] = x + h;
            us[i+1] = u + (k1u + 2*k2u + 2*k3u + k4u) / 6.0;
            vs[i+1] = v + (k1v + 2*k2v + 2*k3v + k4v) / 6.0;
        }
        return new double[][]{xs, us, vs};
    }

    // ════════════════════════════════════════════════════════
    //   МЕТОД АДАМСА 3-го порядка для системы
    //   yi+1 = yi + h*(23f'i - 16f'i-1 + 5f'i-2)/12
    // ════════════════════════════════════════════════════════

    static double[][] adams3(int n) {
        double h = (B - A) / n;
        double[] xs = new double[n + 1];
        double[] us = new double[n + 1];
        double[] vs = new double[n + 1];

        // Стартовые 3 точки (i=0,1,2) методом РК4
        double[][] start = rk4System(n);
        for (int i = 0; i <= Math.min(2, n); i++) {
            xs[i] = start[0][i]; us[i] = start[1][i]; vs[i] = start[2][i];
        }
        // Шаги Адамса начиная с i=2 (предсказываем i=3 и далее)
        for (int i = 2; i < n; i++) {
            double fu2 = fu(xs[i],   us[i],   vs[i]);
            double fu1 = fu(xs[i-1], us[i-1], vs[i-1]);
            double fu0 = fu(xs[i-2], us[i-2], vs[i-2]);
            double fv2 = fv(xs[i],   us[i],   vs[i]);
            double fv1 = fv(xs[i-1], us[i-1], vs[i-1]);
            double fv0 = fv(xs[i-2], us[i-2], vs[i-2]);
            xs[i+1] = xs[i] + h;
            us[i+1] = us[i] + h * (23*fu2 - 16*fu1 + 5*fu0) / 12.0;
            vs[i+1] = vs[i] + h * (23*fv2 - 16*fv1 + 5*fv0) / 12.0;
        }
        return new double[][]{xs, us, vs};
    }

    // ════════════════════════════════════════════════════════
    //   МЕТОД АДАМСА 4-го порядка для системы
    //   yi+1 = yi + h*(55f'i - 59f'i-1 + 37f'i-2 - 9f'i-3)/24
    // ════════════════════════════════════════════════════════

    static double[][] adams4(int n) {
        double h = (B - A) / n;
        double[] xs = new double[n + 1];
        double[] us = new double[n + 1];
        double[] vs = new double[n + 1];

        // Стартовые 4 точки (i=0..3) методом РК4
        double[][] start = rk4System(n);
        for (int i = 0; i <= Math.min(3, n); i++) {
            xs[i] = start[0][i]; us[i] = start[1][i]; vs[i] = start[2][i];
        }
        for (int i = 3; i < n; i++) {
            double fu3 = fu(xs[i],   us[i],   vs[i]);
            double fu2 = fu(xs[i-1], us[i-1], vs[i-1]);
            double fu1 = fu(xs[i-2], us[i-2], vs[i-2]);
            double fu0 = fu(xs[i-3], us[i-3], vs[i-3]);
            double fv3 = fv(xs[i],   us[i],   vs[i]);
            double fv2 = fv(xs[i-1], us[i-1], vs[i-1]);
            double fv1 = fv(xs[i-2], us[i-2], vs[i-2]);
            double fv0 = fv(xs[i-3], us[i-3], vs[i-3]);
            xs[i+1] = xs[i] + h;
            us[i+1] = us[i] + h * (55*fu3 - 59*fu2 + 37*fu1 - 9*fu0) / 24.0;
            vs[i+1] = vs[i] + h * (55*fv3 - 59*fv2 + 37*fv1 - 9*fv0) / 24.0;
        }
        return new double[][]{xs, us, vs};
    }

    // ════════════════════════════════════════════════════════
    //   ДВОЙНОЙ ПЕРЕСЧЁТ — скалярный метод (ур-е 1)
    // ════════════════════════════════════════════════════════

    interface ScalarMethod { double[] run(int n); }

    static void doubleRecalcScalar(ScalarMethod method, String name) {
        header("МЕТОД: " + name + " (уравнение 1)");
        System.out.println("  Алгоритм: двойной пересчёт (n удваивается до сходимости)");
        System.out.printf("  Критерий: max|y_curr - y_prev| < eps = %.3f%n%n", EPS);

        int n = 2;
        double[] yPrev = method.run(n);
        int iter = 1;

        while (true) {
            n *= 2;
            double[] yCurr = method.run(n);
            iter++;

            double maxDiff = 0;
            // Совпадающие узлы: каждый 2-й текущего = каждый предыдущего
            for (int i = 0; i < yPrev.length; i++) {
                int j = 2 * i;
                if (j < yCurr.length)
                    maxDiff = Math.max(maxDiff, Math.abs(yCurr[j] - yPrev[i]));
            }
            System.out.printf("  Итерация %d: n = %-6d  max|Δy| = %.6e%n", iter, n, maxDiff);

            if (maxDiff < EPS) {
                System.out.printf("%n  Сходимость достигнута: n = %d, итераций = %d%n%n", n, iter);
                printScalarTable(yPrev, yCurr, n, name);
                return;
            }
            yPrev = yCurr;
        }
    }

    static void printScalarTable(double[] yPrev, double[] yCurr, int n, String name) {
        System.out.printf("  Результаты (%s):%n", name);
        System.out.printf("  n_посл = %d (шаг h = %.6f),  n_предпосл = %d%n%n", n, (B-A)/n, n/2);

        String hdr = String.format("  %-10s %-18s %-18s %-12s",
                "xk", "y (предпосл n=" + n/2 + ")", "y (послед n=" + n + ")", "|Δy|");
        System.out.println(hdr);
        System.out.println("  " + "─".repeat(62));

        // Последние 16 точек текущего, совпадающие с предыдущим
        int total = yCurr.length;
        int start = Math.max(0, total - 16);
        double h  = (B - A) / n;
        double hp = (B - A) / (n / 2);

        for (int i = start; i < total; i++) {
            double x = A + i * h;
            // Проверяем есть ли совпадающий узел в предыдущей сетке
            int iPrev = (int) Math.round((x - A) / hp);
            boolean hasPrev = iPrev < yPrev.length &&
                    Math.abs(A + iPrev * hp - x) < 1e-12;
            if (hasPrev) {
                double diff = Math.abs(yCurr[i] - yPrev[iPrev]);
                System.out.printf("  %-10.6f %-18.6f %-18.6f %-12.2e%n",
                        x, yPrev[iPrev], yCurr[i], diff);
            } else {
                System.out.printf("  %-10.6f %-18s %-18.6f %-12s%n",
                        x, "—", yCurr[i], "—");
            }
        }
    }

    // ════════════════════════════════════════════════════════
    //   ДВОЙНОЙ ПЕРЕСЧЁТ — системный метод (ур-е 2)
    // ════════════════════════════════════════════════════════

    interface SystemMethod { double[][] run(int n); }

    static void doubleRecalcSystem(SystemMethod method, String name, int nStart) {
        header("МЕТОД: " + name + " (уравнение 2)");
        System.out.println("  Уравнение 2 решается как система: u'=v, v'=cos(1.5x+u)+(x-u)");
        System.out.printf("  Критерий: max|u_curr - u_prev| < eps = %.3f%n%n", EPS);

        int n = nStart;
        double[][] prev = method.run(n);
        int iter = 1;

        while (true) {
            n *= 2;
            double[][] curr = method.run(n);
            iter++;

            // Строим словарь предыдущих узлов
            double maxDiff = 0;
            double[] xp = prev[0], up = prev[1];
            double[] xc = curr[0], uc = curr[1];

            Map<Long, Double> prevMap = new HashMap<>();
            for (int i = 0; i < xp.length; i++)
                prevMap.put(Math.round(xp[i] * 1e9), up[i]);

            for (int i = 0; i < xc.length; i++) {
                Long key = Math.round(xc[i] * 1e9);
                if (prevMap.containsKey(key))
                    maxDiff = Math.max(maxDiff, Math.abs(uc[i] - prevMap.get(key)));
            }
            System.out.printf("  Итерация %d: n = %-6d  max|Δy| = %.6e%n", iter, n, maxDiff);

            if (maxDiff < EPS) {
                System.out.printf("%n  Сходимость достигнута: n = %d, итераций = %d%n%n", n, iter);
                printSystemTable(prev, curr, n, name);
                return;
            }
            prev = curr;
        }
    }

    static void printSystemTable(double[][] prev, double[][] curr, int n, String name) {
        System.out.printf("  Результаты (%s):%n", name);
        System.out.printf("  n_посл = %d (шаг h = %.6f),  n_предпосл = %d%n%n",
                n, (B - A) / n, n / 2);

        String hdr = String.format("  %-10s %-18s %-18s %-12s",
                "xk", "y (предпосл n=" + n/2 + ")", "y (послед n=" + n + ")", "|Δy|");
        System.out.println(hdr);
        System.out.println("  " + "─".repeat(62));

        double[] xp = prev[0], up = prev[1];
        double[] xc = curr[0], uc = curr[1];

        // Словарь предыдущего
        Map<Long, Double> prevMap = new HashMap<>();
        for (int i = 0; i < xp.length; i++)
            prevMap.put(Math.round(xp[i] * 1e9), up[i]);

        int total = xc.length;
        int start = Math.max(0, total - 16);
        for (int i = start; i < total; i++) {
            Long key = Math.round(xc[i] * 1e9);
            if (prevMap.containsKey(key)) {
                double diff = Math.abs(uc[i] - prevMap.get(key));
                System.out.printf("  %-10.6f %-18.6f %-18.6f %-12.2e%n",
                        xc[i], prevMap.get(key), uc[i], diff);
            } else {
                System.out.printf("  %-10.6f %-18s %-18.6f %-12s%n",
                        xc[i], "—", uc[i], "—");
            }
        }
    }

    // ════════════════════════════════════════════════════════
    //   Вспомогательное
    // ════════════════════════════════════════════════════════

    static void header(String title) {
        System.out.println("\n" + "═".repeat(72));
        int pad = Math.max(0, (72 - title.length()) / 2);
        System.out.println(" ".repeat(pad) + title);
        System.out.println("═".repeat(72));
    }

    // ════════════════════════════════════════════════════════
    //   main
    // ════════════════════════════════════════════════════════

    public static void main(String[] args) {
        System.out.println("═".repeat(72));
        System.out.println("   Лабораторная работа №5. Вариант 4.");
        System.out.println("   Численное решение ОДУ");
        System.out.println("═".repeat(72));
        System.out.println("  Уравнение 1: y' = cos(1.5+x) + 0.1·y², y(0)=0, x∈[0;0.5]");
        System.out.println("  Уравнение 2: y'' = cos(1.5x+y) + (x-y), y(0)=0, y'(0)=1, x∈[0;0.5]");
        System.out.printf("  Точность: ε = %.3f%n", EPS);

        // ── Уравнение 1 ─────────────────────────────────────
        System.out.println("\n" + "─".repeat(72));
        System.out.println("  УРАВНЕНИЕ 1 (ОДУ первого порядка)");
        System.out.println("  y' = cos(1.5 + x) + 0.1·y²,  y(0) = 0");
        System.out.println("─".repeat(72));
        System.out.println("  Метод Эйлера-Коши (формулы):");
        System.out.println("    k1 = f(xk, yk)");
        System.out.println("    ŷ  = yk + h·k1           (предиктор)");
        System.out.println("    k2 = f(xk+h, ŷ)");
        System.out.println("    yk+1 = yk + h·(k1+k2)/2  (корректор)");
        System.out.println();
        System.out.println("  Метод РК4 (формулы):");
        System.out.println("    k1 = h·f(xk, yk)");
        System.out.println("    k2 = h·f(xk+h/2, yk+k1/2)");
        System.out.println("    k3 = h·f(xk+h/2, yk+k2/2)");
        System.out.println("    k4 = h·f(xk+h, yk+k3)");
        System.out.println("    yk+1 = yk + (k1+2k2+2k3+k4)/6");

        doubleRecalcScalar(ODESolver::eulerKaushi, "Эйлер-Коши (порядок 2)");
        doubleRecalcScalar(ODESolver::rungeKutta4, "Рунге-Кутта 4 (порядок 4)");

        // ── Уравнение 2 ─────────────────────────────────────
        System.out.println("\n" + "─".repeat(72));
        System.out.println("  УРАВНЕНИЕ 2 (ОДУ второго порядка)");
        System.out.println("  y'' = cos(1.5x + y) + (x − y),  y(0)=0,  y'(0)=1");
        System.out.println("─".repeat(72));
        System.out.println("  Замена переменных для сведения к системе 1-го порядка:");
        System.out.println("    Пусть u = y,  v = y'");
        System.out.println("    Тогда: u' = v");
        System.out.println("           v' = cos(1.5x + u) + (x − u)");
        System.out.println("    Начальные условия: u(0) = 0,  v(0) = 1");
        System.out.println();
        System.out.println("  Метод Адамса 3-го порядка:");
        System.out.println("    yi+1 = yi + h·(23f'i − 16f'i-1 + 5f'i-2)/12");
        System.out.println("    Стартовые 3 точки получены методом РК4");
        System.out.println();
        System.out.println("  Метод Адамса 4-го порядка:");
        System.out.println("    yi+1 = yi + h·(55f'i − 59f'i-1 + 37f'i-2 − 9f'i-3)/24");
        System.out.println("    Стартовые 4 точки получены методом РК4");

        doubleRecalcSystem(n -> adams3(n), "Адамс 3-й порядок", 8);
        doubleRecalcSystem(n -> adams4(n), "Адамс 4-й порядок", 16);

        // ── Итоговые значения ────────────────────────────────
        header("ИТОГОВЫЕ ЗНАЧЕНИЯ В ТОЧКЕ x = 0.5");
        double[] ek = eulerKaushi(4);
        double[] rk = rungeKutta4(4);
        double[][] a3 = adams3(16);
        double[][] a4 = adams4(32);
        System.out.printf("  %-30s y(0.5) = %10.4f%n", "Эйлер-Коши (n=4):",    ek[ek.length-1]);
        System.out.printf("  %-30s y(0.5) = %10.4f%n", "Рунге-Кутта 4 (n=4):", rk[rk.length-1]);
        System.out.printf("  %-30s y(0.5) = %10.4f%n", "Адамс-3 (n=16):",       a3[1][a3[1].length-1]);
        System.out.printf("  %-30s y(0.5) = %10.4f%n", "Адамс-4 (n=32):",       a4[1][a4[1].length-1]);
        System.out.println("\n  Погрешности методов (оценка O(h^m)):");
        System.out.println("  • Эйлер-Коши:    O(h²)  — 2-й порядок");
        System.out.println("  • Рунге-Кутта 4: O(h⁴)  — 4-й порядок, наиболее точен для ур-я 1");
        System.out.println("  • Адамс-3:       O(h³)  — 3-й порядок");
        System.out.println("  • Адамс-4:       O(h⁴)  — 4-й порядок, ~4× меньше вычислений vs РК4");
        System.out.println("═".repeat(72));
    }
}