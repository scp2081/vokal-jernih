/* Vokal Jernih: high-pass, noise gate, EQ 3 band, compressor, limiter */
#include <obs-module.h>
#include <math.h>
#include <string.h>

OBS_DECLARE_MODULE()

#define PI_F 3.14159265f
#define STAGES 4

struct biquad { float b0, b1, b2, a1, a2; };

struct vj {
	obs_source_t *ctx;
	struct biquad f[STAGES];
	float z[MAX_AV_PLANES][STAGES][2];
	float gate_db, thresh_db, ratio, makeup;
	float env, gate_gain, comp_env;
	float env_rel, g_att, g_rel, c_att, c_rel;
	int hold, hold_len;
};

static float coef(float ms, float sr) { return expf(-1.0f / (ms * 0.001f * sr)); }

static void set_bq(struct biquad *f, float b0, float b1, float b2, float a0, float a1, float a2)
{
	f->b0 = b0 / a0; f->b1 = b1 / a0; f->b2 = b2 / a0;
	f->a1 = a1 / a0; f->a2 = a2 / a0;
}

static void highpass(struct biquad *f, float hz, float sr)
{
	float w = 2 * PI_F * hz / sr, c = cosf(w), al = sinf(w) / 1.414f;
	set_bq(f, (1 + c) / 2, -(1 + c), (1 + c) / 2, 1 + al, -2 * c, 1 - al);
}

static void peak(struct biquad *f, float hz, float q, float db, float sr)
{
	float w = 2 * PI_F * hz / sr, c = cosf(w), al = sinf(w) / (2 * q);
	float A = powf(10, db / 40);
	set_bq(f, 1 + al * A, -2 * c, 1 - al * A, 1 + al / A, -2 * c, 1 - al / A);
}

static void vj_update(void *data, obs_data_t *s)
{
	struct vj *v = data;
	float sr = (float)audio_output_get_sample_rate(obs_get_audio());

	highpass(&v->f[0], (float)obs_data_get_double(s, "hpf"), sr);
	peak(&v->f[1], 200, 0.8f, (float)obs_data_get_double(s, "low"), sr);
	peak(&v->f[2], 3000, 0.9f, (float)obs_data_get_double(s, "mid"), sr);
	peak(&v->f[3], 9000, 0.7f, (float)obs_data_get_double(s, "high"), sr);

	v->gate_db = (float)obs_data_get_double(s, "gate");
	v->thresh_db = (float)obs_data_get_double(s, "thresh");
	v->ratio = (float)obs_data_get_double(s, "ratio");
	v->makeup = (float)obs_data_get_double(s, "makeup");

	v->env_rel = coef(50, sr);
	v->g_att = coef(5, sr);
	v->g_rel = coef(150, sr);
	v->c_att = coef(8, sr);
	v->c_rel = coef(120, sr);
	v->hold_len = (int)(0.2f * sr);
}

static const char *vj_name(void *unused)
{
	UNUSED_PARAMETER(unused);
	return "Vokal Jernih";
}

static void *vj_create(obs_data_t *s, obs_source_t *ctx)
{
	struct vj *v = bzalloc(sizeof(*v));
	v->ctx = ctx;
	vj_update(v, s);
	return v;
}

static void vj_destroy(void *data) { bfree(data); }

static struct obs_audio_data *vj_audio(void *data, struct obs_audio_data *a)
{
	struct vj *v = data;
	float **d = (float **)a->data;

	for (uint32_t i = 0; i < a->frames; i++) {
		float level = 0;

		for (int c = 0; c < MAX_AV_PLANES && d[c]; c++) {
			float x = d[c][i];
			for (int k = 0; k < STAGES; k++) {
				struct biquad *f = &v->f[k];
				float *z = v->z[c][k];
				float y = f->b0 * x + z[0];
				z[0] = f->b1 * x - f->a1 * y + z[1];
				z[1] = f->b2 * x - f->a2 * y;
				x = y;
			}
			d[c][i] = x;
			if (fabsf(x) > level)
				level = fabsf(x);
		}

		/* noise gate */
		v->env = level > v->env ? level : v->env * v->env_rel;
		if (20 * log10f(v->env + 1e-9f) > v->gate_db)
			v->hold = v->hold_len;
		else if (v->hold > 0)
			v->hold--;
		float target = v->hold > 0 ? 1.0f : 0.05f;
		float gc = target > v->gate_gain ? v->g_att : v->g_rel;
		v->gate_gain = target + gc * (v->gate_gain - target);

		/* compressor */
		float cc = level > v->comp_env ? v->c_att : v->c_rel;
		v->comp_env = level + cc * (v->comp_env - level);
		float over = 20 * log10f(v->comp_env + 1e-9f) - v->thresh_db;
		float red = over > 0 ? over * (1 - 1 / v->ratio) : 0;
		float gain = v->gate_gain * powf(10, (v->makeup - red) / 20);

		/* limiter di -1 dB */
		float top = level * gain;
		if (top > 0.891f)
			gain *= 0.891f / top;

		for (int c = 0; c < MAX_AV_PLANES && d[c]; c++)
			d[c][i] *= gain;
	}
	return a;
}

#define PARAMS(X) \
	X("hpf", "High-pass (Hz)", 40, 200, 5, 80) \
	X("gate", "Ambang noise gate (dB)", -70, -20, 1, -45) \
	X("low", "EQ rendah / mendem (dB)", -12, 12, 0.5, -2) \
	X("mid", "EQ kejelasan (dB)", -12, 12, 0.5, 2.5) \
	X("high", "EQ kecerahan (dB)", -12, 12, 0.5, 2) \
	X("thresh", "Ambang compressor (dB)", -40, 0, 1, -18) \
	X("ratio", "Rasio compressor", 1, 10, 0.5, 3) \
	X("makeup", "Tambahan volume (dB)", 0, 18, 0.5, 4)

static obs_properties_t *vj_props(void *unused)
{
	UNUSED_PARAMETER(unused);
	obs_properties_t *p = obs_properties_create();
#define ADD(id, label, mn, mx, st, def) obs_properties_add_float_slider(p, id, label, mn, mx, st);
	PARAMS(ADD)
	return p;
}

static void vj_defaults(obs_data_t *s)
{
#define DEF(id, label, mn, mx, st, def) obs_data_set_default_double(s, id, def);
	PARAMS(DEF)
}

bool obs_module_load(void)
{
	static struct obs_source_info info = {
		.id = "vokal_jernih_filter",
		.type = OBS_SOURCE_TYPE_FILTER,
		.output_flags = OBS_SOURCE_AUDIO,
		.get_name = vj_name,
		.create = vj_create,
		.destroy = vj_destroy,
		.update = vj_update,
		.filter_audio = vj_audio,
		.get_properties = vj_props,
		.get_defaults = vj_defaults,
	};
	obs_register_source(&info);
	return true;
}
