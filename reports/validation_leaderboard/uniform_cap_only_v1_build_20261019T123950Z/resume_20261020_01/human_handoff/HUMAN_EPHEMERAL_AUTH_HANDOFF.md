# uniform-cap-only-v1: human ephemeral authentication handoff

作成時点: 2026-10-20 08:40 JST / 2026-10-19 23:40 UTC。**VERIFIED: installed CLIプログラムのsource確認のみ**。この文書の作成ではCLI実行、認証、HTTP request、credential/config file・環境変数の読取を行っていない。live account、quota、in-flight、validation受付はすべてUNKNOWN。

この手順へ進む条件は、render、one-variable output audit、prep dry-run、full prep、独立.vcc auditがすべてPASSし、prediction/.vcc/planのSHAを固定したこと。artifact状態は`READY_FOR_HUMAN_AUTH_AND_SUBMIT`、実行状態は`STOP_PENDING_HUMAN_EPHEMERAL_AUTH`とする。build中に認証を要求しない。認証未実施のartifactを`SUBMISSION_READY`とは呼ばない。

## sourceから確認できたread-only interface

| 確認対象 | sourceで確認したinterface | sourceで確認できるfield・限界 |
|---|---|---|
| account/team | `GET /api/cli/me` / `vcc.api.get_me(endpoint, token)` | `team_name`, `team_id`, `can_submit`, `blockers`。同じresponseにはemail/name等も含まれるためraw保存・chat共有をしない。 |
| account CLI | `vcc whoami --json` | JSONは`identity`下に上記field、外側に`cached`を出す。ただし最初にprofile stateを読み、network failure時にはcached identityを返せる。この厳格なhandoffでは通常のwhoamiをそのままfresh/no-saved-state証明に使用しない。 |
| 日次制限 | `GET /api/cli/submissions/limits` / `vcc.api.get_limits(endpoint, token)` | docstringで確立しているfieldは`limit_reached: bool`のみ。validation用のnumeric remaining、used、day、panel、phase fieldはこのsourceからは確立しない。CLI側は`limit_reached`のtruthinessだけを検査している。 |
| 既知の1 entry | `GET /api/cli/submissions/{entry_id}` / `vcc.api.get_submission(endpoint, token, entry_id)`。CLIは`vcc status <entry_id> --json` | sourceはcaller-ownedの1件にscopeされたlookupと説明する。`status`を読む。これはteam全体のentry一覧・空状態の証明ではない。CLI routeにはwhoamiと同じprofile読取がある。 |
| team全体のin-flight不在 | **UNKNOWN** | 検査したinstalled API/CLIにteam-entry-list用の確立したread-only interfaceは見つからない。local pending-upload bookkeepingの不在、既知entryのterminal状態、owner-scoped404だけではteam全体が空とは証明できない。 |
| validation A/B/C受付・phase | **UNKNOWN** | 検査したsourceに受付可否・validation panelを返す確立したread-only route/fieldはない。`/me.can_submit=true`や`limit_reached=false`だけでA/B/C受付中とは判定しない。 |
| version | source constant `vcc.__version__ = "0.2.0"`。humanが後で使えるsupported commandは`vcc version --json` | この作業ではcommandを実行していない。distributionのlive version情報はhuman実行時に確認する。upgradeは自動実行しない。 |

`GET /api/cli/datasets`の`available`はdataset download可否であり、submission受付可否の代用にはしない。entry作成後の`is_final`はserverがentry作成時に付けるflagであり、事前の受付確認でもterminal判定でもない。test submission、create entry、cancel、downloadで確認を代用しない。

## 本人だけが行う認証

すべてのartifact gateがPASSした後、本人のローカル端末でhidden input（Bashの`read -r -s`等）にだけtokenを入力する。shell tracingを無効にし、tokenのliteralをcommandへ貼らない。tokenは短命subshell内の`VCC_TOKEN`としてhuman-owned commandへ一時的に渡し、終了・中断時に変数をunsetする。tokenをfile、shell history、terminal出力、chat、Codex、ログ、スクリーンショットへ出さない。`vcc login`や永続保存、revoked credentialの再利用、Codexによるlogin代行をしない。

厳格なread-only helperの**設計**は以下。helperは今回実装・実行していない。

1. 本人が確認した正しいproduction HTTPS endpointを明示指定する。saved profile、credential store、環境からendpointを探索しない。未確認endpointへBearer tokenを送らない。
2. tokenは本人がcommandに一時設定した`VCC_TOKEN`からprocess memory内だけで扱う。installed CLIの`_auth_context`やcached profileに依存しない。必要ならstdlib HTTPSで、sourceに存在する上記GETだけを行う設計とする。redirect先への認証転送、retryによるentry作成、raw request/headerのdebug出力を禁止する。
3. `/api/cli/me`と`/api/cli/submissions/limits`のfresh HTTP responseを得る。network/auth/JSON/schema errorはSTOP。offline cache fallbackをしない。
4. identityは以下のallowlist判定だけを出力する。email/name/display_name/organization/token_source、Authorization header、raw exception bodyを出力しない。sourceに存在しても個人情報をreportへ保存しない。
5. documented fieldが欠ける、type不正、結果がUNKNOWNの場合はそのgateをPASSにしない。live responseに追加fieldがあっても、名前や意味を推測してquota/in-flight/validation gateへ割り当てない。正式な説明を先に確認する。

## submit前の必須判定

| 必須gate | PASS条件 |
|---|---|
| fresh identity | fresh successful `/me` responseであり、cached responseでないこと。 |
| team | `team_name`が厳密に`Toshi`、`team_id`が厳密に`Fw2nY4ZmIxMozDnzFKPC`。 |
| account | `can_submit`がboolean `true`、`blockers`が空のlist `[]`。missing/null/別typeをemptyとみなさない。 |
| in-flight | team全体で処理中entryが0であることを、現在のofficial authenticated UIまたは確立したserver interfaceで確認する。確認可能なviewがなければUNKNOWN→STOP。 |
| remaining validation quota | submitする瞬間のUTC日に、validationに使える残数が1以上と確認できること。`limit_reached=false`は補助条件であり、それだけでnumeric remainingやvalidation用枠を作らない。UI/serverで具体値または同等の明示許可を確認できなければUNKNOWN→STOP。 |
| validation受付 | 現時点でA/B/Cのvalidation submissionを受け付けているというofficialな明示証拠があること。日付、dataset download可否、can_submitだけから推定しない。 |
| artifact/plan | candidateの.vcc SHAとplan SHAが凍結値と一致し、ABCでありfinal D/E/Fではなく、独立auditがPASS。 |
| submission count | このcandidateのsubmit/upload実行数が0、既存entryが未作成であること。作成済みなら新規entryを作らない。 |

既知entryを個別に読む場合、source上のin-progress集合は`uploading`, `launching`, `pending`, `scoring`、known terminal集合は`published`, `failed`, `hidden_admin`, `superseded`。未知status・欠損statusをterminalとみなさない。local CLIのcourtesy checkがnetwork errorをskipできることや、serverのcreate-time409 guardに依存して、この事前gateを迂回しない。

UTC日はJST日付と異なりうる。build前の「今日の残枠」を引き継がず、submit直前のcurrent UTC date/timeをevidenceに付ける。受付期間・phaseについてこの文書はlive確認を行っていない。

## 人間から共有してよい最小evidence

共有するのは、UTC/JST確認時刻、version、expected teamとの一致boolean、`can_submit=true`/`blockers_empty=true`、team in-flight件数、確認済みvalidation残数、A/B/C受付可否、証拠を確認したofficial view/説明の名前、artifact/plan SHA、candidate submit countだけ。token・credential・raw whoamiを共有しない。

report内で使う`validation_abc_allowed`、`remaining_validation_quota`、`team_inflight_count`等は**内部evidence項目の名前**であり、installed APIの実在fieldとは主張しない。確認元・意味が未確立なら値はUNKNOWNのままとする。

本人認証後に全gateがPASSした場合だけ、すでに承認された1件をexact message `uniform-cap-only-v1: toki315 + B/C 2-50kb CPM cap only`で実行できる。`-m`のみ、`-d`禁止。本文書はsubmit wrapperを実装せず、submissionを実行しない。upload中断時は同じentryのresumeだけを使い、新entry・2件目・final submissionを作らない。

tokenなし、認証拒否、quota不明/0、in-flight不明、A/B/C受付不明・停止の場合はsubmitせずartifactを保持し、`BUILT_NOT_SUBMITTED_AUTH_OR_QUOTA_UNAVAILABLE`を記録する。render/prep/auditのPASSはそのまま保存し、認証不足をbuild失敗へ置き換えない。Safe、PB closure、seed禁止は維持する。
