import numpy as np
import torch
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve, solve_discrete_are


class GroundTruthAUV:
    def __init__(self):
        self.p = {
            "m": 116.0,
            "Iyy": 13.1,
            "xG": 0.01,
            "Z_w": -72.7,
            "Z_q": -58.4,
            "M_w": -1.32,
            "M_q": -8.05,
            "Z_w_dot": -38.2,
            "Z_q_dot": -4.19,
            "M_w_dot": -4.19,
            "M_q_dot": -12.9,
            "B": 200.0,
            "W": 200.0,
            "zB": 0.02,
            "zG": 0.02,
            "Z_delta": -36.9,
            "M_delta": -14.8,
            "Z_ww": -5.0,
            "Z_qq": -5.0,
            "M_ww": -1.0,
            "M_qq": -1.0,
            "Z_uu_delta": -6.15,
            "M_uu_delta": -6.15,
            "u": 2.0,
        }
        m, x_g, i_yy = self.p["m"], self.p["xG"], self.p["Iyy"]
        m_11 = m - self.p["Z_w_dot"]
        m_12 = -m * x_g - self.p["Z_q_dot"]
        m_21 = -m * x_g - self.p["M_w_dot"]
        m_22 = i_yy - self.p["M_q_dot"]
        self.mass_matrix = np.array([[m_11, m_12], [m_21, m_22]], dtype=float)
        self.mass_matrix_inv = np.linalg.inv(self.mass_matrix)

    def dynamics(self, t, x, u):
        del t
        theta, w, q = x
        delta = float(u)
        p = self.p
        u_fwd = p["u"]

        z_g = (p["B"] - p["W"]) * np.sin(theta)
        m_g = (p["W"] * p["zG"] - p["B"] * p["zB"]) * np.cos(theta)
        z_lin = p["Z_w"] * w + p["Z_q"] * q
        m_lin = p["M_w"] * w + p["M_q"] * q
        z_quad = p["Z_ww"] * w * abs(w) + p["Z_qq"] * q * abs(q)
        m_quad = p["M_ww"] * w * abs(w) + p["M_qq"] * q * abs(q)
        z_u = p["Z_delta"] * delta + p["Z_uu_delta"] * (u_fwd ** 2) * delta
        m_u = p["M_delta"] * delta + p["M_uu_delta"] * (u_fwd ** 2) * delta

        z_total = z_g + z_lin + z_quad + z_u
        m_total = m_g + m_lin + m_quad + m_u
        acc = self.mass_matrix_inv @ np.array([z_total, m_total], dtype=float)
        return np.array([q, acc[0], acc[1]], dtype=float)

    def step(self, x_k, u_k, dt):
        sol = solve_ivp(
            fun=lambda t, x: self.dynamics(t, x, u_k),
            t_span=(0.0, dt),
            y0=np.asarray(x_k, dtype=float),
        )
        return sol.y[:, -1]


class AUVModelLinear42Double(object):
    def __init__(self, params):
        self.params = params
        self.H = self.params["optimizer"]["H"]
        self.dt = self.params["optimizer"]["dt"]
        self.nx = self.params["agent"]["dim"]["nx"]
        self.nu = self.params["agent"]["dim"]["nu"]
        self.g_ny = self.params["agent"]["g_dim"]["ny"]
        self.g_nx = self.params["agent"]["g_dim"]["nx"]
        self.g_nu = self.params["agent"]["g_dim"]["nu"]
        self.pad_g = [0, 2, 3]
        self.g_idx_inputs = [1, 2]
        if self.params["common"]["use_cuda"] and torch.cuda.is_available():
            self.use_cuda = True
            self.torch_device = torch.device("cuda")
            torch.set_default_device(self.torch_device)
        else:
            self.use_cuda = False
            self.torch_device = torch.device("cpu")
            torch.set_default_device(self.torch_device)

        self.A_nom = np.array(
            [
                [9.96543891e-01, 2.84611294e-02, 9.73894954e-02],
                [-6.55570010e-04, 9.22592144e-01, 7.26742947e-02],
                [-6.83941975e-02, 5.55040369e-01, 9.54407448e-01],
            ],
            dtype=float,
        )
        self.B_nom = np.array([[-0.01444151], [-0.03835191], [-0.2893095]], dtype=float)
        self.B_d_np = np.array(
            [[0.0, 0.5 * self.dt ** 2], [self.dt, 0.0], [0.0, self.dt]],
            dtype=float,
        )
        self.B_d_pinv = np.linalg.pinv(self.B_d_np)
        self.B_d = torch.tensor(
            self.B_d_np, device=self.torch_device, dtype=torch.get_default_dtype()
        )
        self.has_nominal_model = True
        self.plant = GroundTruthAUV()
        self._offline_cache = None

        if self.params["agent"]["tight"]["use"] and self.params["agent"]["tight"].get(
            "auto", True
        ):
            self._configure_probability_reachable_set()

    def initial_training_data(self):
        x_train, y_train = self.get_offline_training_data()

        y_train_full = torch.full(
            (self.g_ny, x_train.shape[0], 1 + self.g_nx + self.g_nu),
            torch.nan,
            dtype=torch.get_default_dtype(),
        )
        y_train_full[:, :, 0] = torch.tensor(
            y_train.T, dtype=torch.get_default_dtype()
        )

        return (
            torch.tensor(x_train, dtype=torch.get_default_dtype()),
            y_train_full,
        )

    def get_offline_training_data(self):
        if self._offline_cache is None:
            n_points = self.params["env"]["n_offline_data"]
            u_max = float(self.params["optimizer"]["u_max"][0])
            self._offline_cache = self.generate_offline_data(n_points, u_max)
        return self._offline_cache

    def generate_offline_data(self, n_points, u_max):
        x_true = np.zeros(self.nx, dtype=float)
        z_list = []
        y_list = []
        for k in range(n_points):
            t = k * self.dt * 2.0
            u_k = 15.0 * np.pi / 180.0 * np.sin(0.5 * t)
            u_k += 5.0 * np.pi / 180.0 * np.sin(1.2 * t)
            u_k = float(np.clip(u_k, -u_max, u_max))

            x_next = self.plant.step(x_true, u_k, self.dt)
            g_hat = self.compute_residual_label(x_true, u_k, x_next)

            z_list.append(x_true[self.g_idx_inputs])
            y_list.append(g_hat)
            x_true = x_next

        return np.asarray(z_list), np.asarray(y_list)

    def compute_residual_label(self, x_k, u_k, x_k_next):
        x_pred_lin = self.A_nom @ np.asarray(x_k, dtype=float).reshape(-1, 1)
        x_pred_lin += self.B_nom @ np.asarray([[u_k]], dtype=float)
        err = np.asarray(x_k_next, dtype=float) - x_pred_lin.flatten()
        return self.B_d_pinv @ err

    def get_prior_data(self, xu):
        assert xu.shape[1] == self.g_nx + self.g_nu
        xu_is_tensor = torch.is_tensor(xu)
        xu_np = xu.detach().cpu().numpy() if xu_is_tensor else np.asarray(xu)
        device = xu.device if xu_is_tensor else self.torch_device
        x_full = np.zeros((xu_np.shape[0], self.nx), dtype=float)
        x_full[:, self.g_idx_inputs] = xu_np

        y_ret = torch.full(
            (self.g_ny, xu_np.shape[0], 1 + self.g_nx + self.g_nu),
            torch.nan,
            device=device,
            dtype=torch.get_default_dtype(),
        )
        for i, x_i in enumerate(x_full):
            x_next = self.plant.step(x_i, 0.0, self.dt)
            g_hat = self.compute_residual_label(x_i, 0.0, x_next)
            y_ret[:, i, 0] = torch.tensor(
                g_hat, device=device, dtype=torch.get_default_dtype()
            )
        return y_ret

    def _known_dyn_from_flat(self, xu_flat):
        if torch.is_tensor(xu_flat):
            a_nom = torch.tensor(self.A_nom, device=xu_flat.device, dtype=xu_flat.dtype)
            b_nom = torch.tensor(self.B_nom, device=xu_flat.device, dtype=xu_flat.dtype)
            x_k = xu_flat[..., : self.nx]
            u_k = xu_flat[..., self.nx :]
            return x_k @ a_nom.T + u_k @ b_nom.T

        x_k = xu_flat[..., : self.nx]
        u_k = xu_flat[..., self.nx :]
        return x_k @ self.A_nom.T + u_k @ self.B_nom.T

    def known_dyn(self, xu):
        assert len(xu.shape) == 4
        assert xu.shape[1] == self.nx
        assert xu.shape[3] == self.nx + self.nu

        xu_flat = xu[:, 0, :, :]
        x_next = self._known_dyn_from_flat(xu_flat)
        return x_next.transpose(1, 2)

    def known_dyn_xu(self, xu):
        x_next = self._known_dyn_from_flat(xu)
        if torch.is_tensor(x_next):
            return x_next[0]
        return torch.tensor(x_next[0], device=xu.device, dtype=xu.dtype)

    def get_f_known_jacobian(self, xu):
        assert len(xu.shape) == 4
        assert xu.shape[1] == self.nx
        assert xu.shape[3] == self.nx + self.nu

        ns = xu.shape[0]
        nH = xu.shape[2]
        dtype = xu.dtype
        device = xu.device
        f_val = self.known_dyn(xu)

        df_dxu_grad = torch.zeros(
            (ns, self.nx, nH, 1 + self.nx + self.nu),
            device=device,
            dtype=dtype,
        )
        df_dxu_grad[:, :, :, 0] = f_val

        a_nom = torch.tensor(self.A_nom, device=device, dtype=dtype)
        b_nom = torch.tensor(self.B_nom, device=device, dtype=dtype)
        for row in range(self.nx):
            df_dxu_grad[:, row, :, 1 : 1 + self.nx] = a_nom[row].view(1, 1, -1)
            df_dxu_grad[:, row, :, 1 + self.nx :] = b_nom[row].view(1, 1, -1)
        return df_dxu_grad

    def get_g_xu_hat(self, xu_hat):
        for i in range(xu_hat.shape[1] - 1):
            assert torch.all(xu_hat[:, i, :, 0] == xu_hat[:, i + 1, :, 0])
        return xu_hat[:, 0 : self.g_ny, :, self.g_idx_inputs]

    def transform_sensitivity(self, dg_dxu_grad, xu_hat):
        del xu_hat
        return dg_dxu_grad

    def discrete_dyn(self, xu):
        assert xu.shape[1] == self.nx + self.nu

        xu_np = xu.detach().cpu().numpy()
        x_next = np.zeros((xu_np.shape[0], self.nx), dtype=float)
        for i, row in enumerate(xu_np):
            x_next[i] = self.plant.step(row[: self.nx], row[self.nx], self.dt)
        return torch.tensor(x_next, device=xu.device, dtype=xu.dtype)

    def propagate_true_dynamics(self, x_init, U):
        state_list = [np.asarray(x_init, dtype=float)]
        for u_k in U:
            xu = torch.tensor(
                np.hstack([state_list[-1], np.atleast_1d(u_k)]),
                dtype=torch.get_default_dtype(),
            ).reshape(1, -1)
            state_kp1 = self.discrete_dyn(xu).cpu().numpy().reshape(-1)
            state_list.append(state_kp1)
        return np.stack(state_list)

    def get_reference_trajectory(self, k, horizon=None):
        if horizon is None:
            horizon = self.H + 1

        t0 = k * self.dt
        times = t0 + np.arange(horizon) * self.dt
        ramp_time = 2.0
        xp = [
            0.0,
            2.0,
            2.0 + ramp_time,
            8.0,
            8.0 + ramp_time,
            16.0,
            16.0 + ramp_time,
            25.0,
            25.0 + ramp_time,
            32.0,
            32.0 + ramp_time,
            40.0,
            40.0 + ramp_time,
        ]
        fp = [0.0, 0.0, 30.0, 30.0, 0.0, 0.0, 30.0, 30.0, 0.0, 0.0, 10.0, 10.0, 0.0]
        theta_ref = np.interp(times, xp, fp)

        ref_traj = np.zeros((horizon, self.nx), dtype=float)
        ref_traj[:, 0] = np.radians(theta_ref)
        return ref_traj

    def _configure_probability_reachable_set(self):
        qx = np.diag(np.asarray(self.params["optimizer"]["Qx"], dtype=float))
        qu = np.diag(np.asarray(self.params["optimizer"]["Qu"], dtype=float))

        p_mat = solve_discrete_are(self.A_nom, self.B_nom, qx, qu)
        k_mat = np.linalg.inv(qu + self.B_nom.T @ p_mat @ self.B_nom) @ (
            self.B_nom.T @ p_mat @ self.A_nom
        )
        lipschitz = self._estimate_nominal_closed_loop_lipschitz(p_mat, k_mat)
        dyn_eps = self._estimate_state_gp_error_bound()
        w_bound = float(self.params["agent"]["tight"].get("w_bound", 0.0))

        self.params["optimizer"]["terminal_tightening"]["P"] = p_mat.tolist()
        self.params["optimizer"]["terminal_tightening"]["K"] = k_mat.tolist()
        self.params["optimizer"]["terminal_tightening"]["delta"] = 1.0
        self.params["agent"]["tight"]["Lipschitz"] = float(lipschitz)
        self.params["agent"]["tight"]["dyn_eps"] = float(dyn_eps)
        self.params["agent"]["tight"]["w_bound"] = float(w_bound)

        print(
            "[AUV Tightening] "
            f"L={lipschitz:.4f}, dyn_eps={dyn_eps:.4e}, w_bound={w_bound:.4e}"
        )
        print(f"[AUV Tightening] K={k_mat}")
        print(f"[AUV Tightening] P=\n{p_mat}")

    def _estimate_nominal_closed_loop_lipschitz(self, p_mat, k_mat):
        a_cl = self.A_nom - self.B_nom @ k_mat
        eigvals, eigvecs = np.linalg.eigh(p_mat)
        p_sqrt = eigvecs @ np.diag(np.sqrt(eigvals)) @ eigvecs.T
        p_inv_sqrt = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        return np.linalg.norm(p_sqrt @ a_cl @ p_inv_sqrt, 2)

    def _estimate_state_gp_error_bound(self):
        z_train, y_train = self.get_offline_training_data()
        lengthscale = np.asarray(
            self.params["agent"]["Dyn_gp_lengthscale"]["both"][0][0], dtype=float
        )
        outputscale = np.asarray(
            self.params["agent"]["Dyn_gp_outputscale"]["both"], dtype=float
        )
        noise = float(self.params["agent"]["Dyn_gp_noise"])
        sigma_level = float(self.params["agent"]["tight"].get("sigma_level", 2.0))
        grid_margin = np.asarray(
            self.params["agent"]["tight"].get("grid_margin", [0.05, 0.05]), dtype=float
        )
        grid_size = int(self.params["agent"]["tight"].get("grid_size", 31))

        scaled = (z_train[:, None, :] - z_train[None, :, :]) / lengthscale
        k_base = np.exp(-0.5 * np.sum(scaled ** 2, axis=-1))

        std_bounds = []
        for out_idx in range(self.g_ny):
            k_mat = outputscale[out_idx] * k_base + noise * np.eye(z_train.shape[0])
            chol = cho_factor(k_mat, lower=True)
            max_var = 0.0
            w_grid = np.linspace(
                z_train[:, 0].min() - grid_margin[0],
                z_train[:, 0].max() + grid_margin[0],
                grid_size,
            )
            q_grid = np.linspace(
                z_train[:, 1].min() - grid_margin[1],
                z_train[:, 1].max() + grid_margin[1],
                grid_size,
            )
            for w_val in w_grid:
                for q_val in q_grid:
                    z_val = np.array([w_val, q_val], dtype=float)
                    k_star = outputscale[out_idx] * np.exp(
                        -0.5 * np.sum(((z_train - z_val) / lengthscale) ** 2, axis=1)
                    )
                    v_vec = cho_solve(chol, k_star)
                    var_val = max(outputscale[out_idx] - k_star @ v_vec, 1e-12)
                    max_var = max(max_var, var_val)
            std_bounds.append(sigma_level * np.sqrt(max_var))

        state_err_bound = np.abs(self.B_d_np @ np.asarray(std_bounds, dtype=float))
        return float(np.max(state_err_bound))

    def get_mpc_tightenings(self):
        h = self.params["optimizer"]["H"]
        p_mat = np.asarray(self.params["optimizer"]["terminal_tightening"]["P"], dtype=float)
        k_mat = np.asarray(self.params["optimizer"]["terminal_tightening"]["K"], dtype=float)
        p_inv = np.linalg.inv(p_mat)
        lipschitz = float(self.params["agent"]["tight"]["Lipschitz"])
        dyn_eps = float(self.params["agent"]["tight"]["dyn_eps"])
        w_bound = float(self.params["agent"]["tight"]["w_bound"])
        var_eps = dyn_eps + w_bound

        tightenings = np.zeros(self.nx + self.nu + 1)
        tilde_eps_list = [tightenings.copy()]
        ci_list = []

        for stage in range(1, h + 1):
            b_eps_k = var_eps * np.sum(np.power(lipschitz, np.arange(0, stage)))
            state_tight = np.sqrt(np.diag(p_inv)) * b_eps_k
            input_tight = np.sqrt(np.diag(k_mat @ p_inv @ k_mat.T)) * b_eps_k
            tilde_eps_list.append(
                np.concatenate([state_tight.tolist(), input_tight.tolist(), [b_eps_k]])
            )
            ci_list.append(b_eps_k)

        return tilde_eps_list, ci_list
