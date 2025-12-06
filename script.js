const D2R = Math.PI / 180;
const R2D = 180 / Math.PI;

const L2 = 12.5;
const L3 = 22.4;
const L4 = 28.0;
const L5 = 21.5;
const L_BC = 27.9; 

const Ax_star = 0;
const Ay_star = 0;
const Bx_star = 29.5;
const By_star = -10.4;
const Y_track = -8.4;

const angle_ABC = 34 * D2R;

let guess_th3 = 0 * D2R;
let guess_th4 = -80 * D2R;

function solvePosition(th2) {
    let th3 = guess_th3;
    let th4 = guess_th4;
    const maxIter = 50;
    const tol = 1e-9;

    for (let i = 0; i < maxIter; i++) {
        const f1 = L2 * Math.cos(th2) + L3 * Math.cos(th3) - L4 * Math.cos(th4) - Bx_star;
        const f2 = L2 * Math.sin(th2) + L3 * Math.sin(th3) - L4 * Math.sin(th4) - By_star;

        if (Math.abs(f1) < tol && Math.abs(f2) < tol) break;

        const J11 = -L3 * Math.sin(th3);
        const J12 = L4 * Math.sin(th4);
        const J21 = L3 * Math.cos(th3);
        const J22 = -L4 * Math.cos(th4);
        const det = J11 * J22 - J12 * J21;

        if (Math.abs(det) < 1e-9) break;

        const dth3 = -(J22 * f1 - J12 * f2) / det;
        const dth4 = -(-J21 * f1 + J11 * f2) / det;

        th3 += dth3;
        th4 += dth4;
    }

    guess_th3 = th3;
    guess_th4 = th4;

    const A = { x: L2 * Math.cos(th2), y: L2 * Math.sin(th2) };
    const B = { x: A.x + L3 * Math.cos(th3), y: A.y + L3 * Math.sin(th3) };

    const th_BC = (th3 + Math.PI) + angle_ABC;
    const C = {
        x: B.x + L_BC * Math.cos(th_BC),
        y: B.y + L_BC * Math.sin(th_BC)
    };

    const dy = Y_track - C.y;
    let dx_offset = 0;
    if (Math.abs(dy) <= L5) {
        dx_offset = Math.sqrt(L5 * L5 - dy * dy);
    }
    const D = { x: C.x - dx_offset, y: Y_track };

    return { th3, th4, th_BC, A, B, C, D };
}

function solveKinematics(th2, w2, alpha2, pos) {
    const { th3, th4, th_BC, C, D } = pos;

    const a11 = -L3 * Math.sin(th3);
    const a12 = L4 * Math.sin(th4);
    const a21 = L3 * Math.cos(th3);
    const a22 = -L4 * Math.cos(th4);

    const b1 = L2 * Math.sin(th2) * w2;
    const b2 = -L2 * Math.cos(th2) * w2;

    const det = a11 * a22 - a12 * a21;
    const w3 = (a22 * b1 - a12 * b2) / det;
    const w4 = (-a21 * b1 + a11 * b2) / det;

    const VBx = -L2 * Math.sin(th2) * w2 - L3 * Math.sin(th3) * w3;
    const VBy = L2 * Math.cos(th2) * w2 + L3 * Math.cos(th3) * w3;

    const VCx = VBx - L_BC * Math.sin(th_BC) * w3;
    const VCy = VBy + L_BC * Math.cos(th_BC) * w3;

    const denom = D.x - C.x;
    const Vdx = (Math.abs(denom) < 1e-5) ? VCx : (VCx + VCy * (D.y - C.y) / denom);

    const A_term = L2 * Math.cos(th2) * w2 * w2 + L3 * Math.cos(th3) * w3 * w3 - L4 * Math.cos(th4) * w4 * w4;
    const B_term = L2 * Math.sin(th2) * w2 * w2 + L3 * Math.sin(th3) * w3 * w3 - L4 * Math.sin(th4) * w4 * w4;

    const c1 = A_term + L2 * Math.sin(th2) * alpha2;
    const c2 = B_term - L2 * Math.cos(th2) * alpha2;

    const alp3 = (a22 * c1 - a12 * c2) / det;
    const alp4 = (-a21 * c1 + a11 * c2) / det;

    const ABx = -L2 * Math.cos(th2) * w2 * w2 - L2 * Math.sin(th2) * alpha2 - L3 * Math.cos(th3) * w3 * w3 - L3 * Math.sin(th3) * alp3;
    const ABy = -L2 * Math.sin(th2) * w2 * w2 + L2 * Math.cos(th2) * alpha2 - L3 * Math.sin(th3) * w3 * w3 + L3 * Math.cos(th3) * alp3;

    const ACx = ABx - L_BC * Math.cos(th_BC) * w3 * w3 - L_BC * Math.sin(th_BC) * alp3;
    const ACy = ABy - L_BC * Math.sin(th_BC) * w3 * w3 + L_BC * Math.cos(th_BC) * alp3;

    const vel_sq_term = Math.pow(Vdx - VCx, 2) + Math.pow(0 - VCy, 2);
    const Adx = (Math.abs(denom) < 1e-5) ? ACx : ((denom) * ACx + (D.y - C.y) * ACy - vel_sq_term) / denom;

    return { w4, alp4, Vdx, Adx };
}

const data = {
    th2: [], pos_D: [], th4_deg: [],
    c1_vel_D: [], c1_acc_D: [], c1_w4: [], c1_alp4: [],
    c2_vel_D: [], c2_acc_D: [], c2_w4: [], c2_alp4: []
};

for (let deg = 0; deg <= 360; deg++) {
    const rad = deg * D2R;
    const pos = solvePosition(rad);

    data.th2.push(deg);
    data.pos_D.push(pos.D.x);
    data.th4_deg.push(pos.th4 * R2D);

    const kin1 = solveKinematics(rad, 12 * (2 * Math.PI / 60), 0, pos);
    data.c1_vel_D.push(kin1.Vdx);
    data.c1_acc_D.push(kin1.Adx);
    data.c1_w4.push(kin1.w4);
    data.c1_alp4.push(kin1.alp4);

    const kin2 = solveKinematics(rad, 0, 3, pos);
    data.c2_vel_D.push(kin2.Vdx);
    data.c2_acc_D.push(kin2.Adx);
    data.c2_w4.push(kin2.w4);
    data.c2_alp4.push(kin2.alp4);
}

const layoutCommon = {
    xaxis: { title: 'Theta 2 (deg)' },
    showlegend: true,
    margin: { t: 50, l: 60, r: 60, b: 50 }
};

Plotly.newPlot('plot_pos_D', [{ x: data.th2, y: data.pos_D, name: 'Dx' }],
    { ...layoutCommon, title: '(a) 滑塊 D 位置', yaxis: { title: 'X (cm)' } });

Plotly.newPlot('plot_ang_4', [{ x: data.th2, y: data.th4_deg, name: 'Theta 4' }],
    { ...layoutCommon, title: '(b) 桿 4 角度', yaxis: { title: 'Angle (deg)' } });

Plotly.newPlot('plot_case1_vel_acc', [
    { x: data.th2, y: data.c1_vel_D, name: 'Vel D' },
    { x: data.th2, y: data.c1_acc_D, name: 'Acc D', yaxis: 'y2' }
], {
    ...layoutCommon, title: '(c-1) Case 1: D 速度與加速度', yaxis: { title: 'Vel' },
    yaxis2: { title: 'Acc', overlaying: 'y', side: 'right' }
});

Plotly.newPlot('plot_case1_ang', [
    { x: data.th2, y: data.c1_w4, name: 'w4' },
    { x: data.th2, y: data.c1_alp4, name: 'alp4', yaxis: 'y2' }
], {
    ...layoutCommon, title: '(c-1) Case 1: 桿4 角速度與角加速度', yaxis: { title: 'w' },
    yaxis2: { title: 'alpha', overlaying: 'y', side: 'right' }
});

Plotly.newPlot('plot_case2_vel_acc', [
    { x: data.th2, y: data.c2_vel_D, name: 'Vel D' },
    { x: data.th2, y: data.c2_acc_D, name: 'Acc D', yaxis: 'y2' }
], {
    ...layoutCommon, title: '(c-2) Case 2: D 速度與加速度', yaxis: { title: 'Vel' },
    yaxis2: { title: 'Acc', overlaying: 'y', side: 'right' }
});

Plotly.newPlot('plot_case2_ang', [
    { x: data.th2, y: data.c2_w4, name: 'w4' },
    { x: data.th2, y: data.c2_alp4, name: 'alp4', yaxis: 'y2' }
], {
    ...layoutCommon, title: '(c-2) Case 2: 桿4 角速度與角加速度', yaxis: { title: 'w' },
    yaxis2: { title: 'alpha', overlaying: 'y', side: 'right' }
});

const minPos = Math.min(...data.pos_D);
const maxPos = Math.max(...data.pos_D);
document.querySelector('#dataTable tbody').innerHTML = `
  <tr><td>滑塊 D 位置 (cm)</td><td>${minPos.toFixed(2)}</td><td>${maxPos.toFixed(2)}</td><td>${(maxPos - minPos).toFixed(2)}</td></tr>
 `;

const cvs = document.getElementById('animationCanvas');
const ctx = cvs.getContext('2d');
const scale = 8, offX = 200, offY = 350;
let animId, isPlaying = false, curTh = 0;

function draw(th) {
    const pos = solvePosition(th);
    ctx.clearRect(0, 0, cvs.width, cvs.height);
    const tr = p => ({ x: offX + p.x * scale, y: offY - p.y * scale });
    const A = tr(pos.A), B = tr(pos.B), C = tr(pos.C), D = tr(pos.D);
    const As = tr({ x: 0, y: 0 }), Bs = tr({ x: Bx_star, y: By_star });

    ctx.lineWidth = 4; ctx.lineJoin = 'round';
    
    ctx.strokeStyle = 'red'; ctx.beginPath(); ctx.moveTo(As.x, As.y); ctx.lineTo(A.x, A.y); ctx.stroke();
    
    ctx.strokeStyle = 'blue'; ctx.beginPath(); ctx.moveTo(Bs.x, Bs.y); ctx.lineTo(B.x, B.y); ctx.stroke();
    
    ctx.strokeStyle = 'green'; ctx.beginPath(); ctx.moveTo(C.x, C.y); ctx.lineTo(D.x, D.y); ctx.stroke();

    ctx.fillStyle = 'rgba(100,100,100,0.3)'; ctx.strokeStyle = 'black';
    ctx.beginPath(); ctx.moveTo(A.x, A.y); ctx.lineTo(B.x, B.y); ctx.lineTo(C.x, C.y); ctx.closePath();
    ctx.fill(); ctx.stroke();

    ctx.fillStyle = 'black'; ctx.beginPath(); ctx.arc(As.x, As.y, 4, 0, 7); ctx.fill();
    ctx.beginPath();
    ctx.arc(Bs.x, Bs.y, 4, 0, 7); ctx.fill();
    ctx.fillStyle = 'orange'; ctx.fillRect(D.x - 15, D.y - 10, 30, 20);

    ctx.fillStyle = 'black';
    ctx.font = '14px Arial';
    ctx.fillText("A*", As.x - 20, As.y + 20); ctx.fillText("B*", Bs.x - 20, Bs.y + 20);
    ctx.fillText("D", D.x, D.y - 20);
}

function animate() {
    draw(curTh);
    document.getElementById('thetaDisplay').innerText = (curTh * R2D).toFixed(0);
    const rpm = document.getElementById('rpmInput').value;
    curTh += (rpm * 2 * Math.PI / 60) * (1 / 60);
    if (curTh > 2 * Math.PI) curTh -= 2 * Math.PI;
    animId = requestAnimationFrame(animate);
}

window.toggleAnimation = function () {
    if (isPlaying) { cancelAnimationFrame(animId); } else { animate(); }
    isPlaying = !isPlaying;
}

draw(0);