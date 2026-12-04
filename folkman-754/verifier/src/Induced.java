import java.util.*;

/**
 * Explicit enumeration of all edges and triangles of G = Cay(Z_n,S), with their edge class / triangle class,
 * and incidence lists per vertex. Used for induced subgraphs G - D (Cauchy interlacing extension).
 */
final class Induced {
    final Cert c;
    final int nE, nT;
    final int[] eX, eY, eCls;        // edge {eX, eY}, class = index in S+
    final int[] tX, tY, tZ, tCls;    // triangle {tX<tY<tZ}, triangle class index
    final int[][] vEdges, vTris;     // incidence lists

    Induced(Cert c) {
        this.c = c;
        int n = c.n;
        List<int[]> E = new ArrayList<>(), T = new ArrayList<>();
        for (int x = 0; x < n; x++) for (int si = 0; si < c.m; si++) E.add(new int[]{x, Cert.mod((long) x + c.Sp[si], n), si});
        int[] nb = c.S;
        for (int x = 0; x < n; x++)
            for (int i = 0; i < nb.length; i++) {
                int y = x + nb[i]; if (y >= n) continue;             // x < y
                for (int k = i + 1; k < nb.length; k++) {
                    int z = x + nb[k]; if (z >= n) continue;         // y < z
                    if (!c.inS[z - y]) continue;
                    T.add(new int[]{x, y, z, c.classIdx.get(c.key(y - x, z - y))});
                }
            }
        nE = E.size(); nT = T.size();
        eX = new int[nE]; eY = new int[nE]; eCls = new int[nE];
        tX = new int[nT]; tY = new int[nT]; tZ = new int[nT]; tCls = new int[nT];
        int[] de = new int[n], dt = new int[n];
        for (int i = 0; i < nE; i++) { int[] e = E.get(i); eX[i] = e[0]; eY[i] = e[1]; eCls[i] = e[2]; de[e[0]]++; de[e[1]]++; }
        for (int i = 0; i < nT; i++) { int[] t = T.get(i); tX[i] = t[0]; tY[i] = t[1]; tZ[i] = t[2]; tCls[i] = t[3]; dt[t[0]]++; dt[t[1]]++; dt[t[2]]++; }
        vEdges = new int[n][]; vTris = new int[n][];
        for (int v = 0; v < n; v++) { vEdges[v] = new int[de[v]]; vTris[v] = new int[dt[v]]; de[v] = 0; dt[v] = 0; }
        for (int i = 0; i < nE; i++) { vEdges[eX[i]][de[eX[i]]++] = i; vEdges[eY[i]][de[eY[i]]++] = i; }
        for (int i = 0; i < nT; i++) for (int v : new int[]{tX[i], tY[i], tZ[i]}) vTris[v][dt[v]++] = i;
    }

    /** Exact {N', SG', SW'} of G - D (counts per class, then exact rational sums). */
    Rat[] stats(boolean[] del) {
        long[] ec = new long[c.m], tc = new long[c.classKey.size()];
        long Np = 0;
        for (int i = 0; i < nE; i++) if (!del[eX[i]] && !del[eY[i]]) { ec[eCls[i]]++; Np++; }
        for (int i = 0; i < nT; i++) if (!del[tX[i]] && !del[tY[i]] && !del[tZ[i]]) tc[tCls[i]]++;
        Rat SG = Rat.ZERO, SW = Rat.ZERO;
        for (int e = 0; e < c.m; e++) SG = SG.add(c.gamma[e].mul(ec[e]));
        for (int k = 0; k < tc.length; k++) SW = SW.add(c.w[k].mul(tc[k]));
        return new Rat[]{Rat.of(Np), SG, SW};
    }
}
